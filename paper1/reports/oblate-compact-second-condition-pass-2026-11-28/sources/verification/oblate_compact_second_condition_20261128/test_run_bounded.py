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
    return [str(number), str(number)]


def terms(number):
    return [] if not number else [{"n":0, "k":0, "coefficient":str(number)}]


def leaves(obj, convert):
    if isinstance(obj, list):
        return [leaves(item, convert) for item in obj]
    return convert(obj)


def exact_solve(solution):
    # The manufactured midpoint is its own inverse, with last diagonal entry -1.
    rhs = solution[:5] + [-solution[5]]
    return {"rhs": leaves(rhs, fixed), "center": leaves(solution, str),
            "residual": leaves([0]*6, fixed), "preconditioned_residual": leaves([0]*6, fixed),
            "correction_radius": "0", "solution": leaves(solution, fixed)}


def manufactured_certificate(hashes, sign=-1):
    """Use Gamma_55(t)=t-1, giving a0_5(t)=-400/(1-t), with explicit curvature jets."""
    b = Fraction(24660, 2**22)
    gram = [[[0]*6 for _ in range(6)] for _ in range(5)]
    for i in range(6):
        gram[0][i][i] = -1 if i==5 else 1
    gram[1][5][5] = 1
    stencil = [[[[0]*6 for _ in range(6)] for _ in range(3)] for _ in range(3)]
    stencil[0][0][0][5] = b
    stencil[0][1][0][0] = sign
    stencil[0][0][2][5] = Fraction(1,8)
    stencil[0][0][4][5] = Fraction(1,4)
    stencil[1][0][2][4] = Fraction(1,8)
    stencil[1][0][3][5] = 1
    stencil[1][2][3][5] = Fraction(1,4)
    stencil[2][0][1][5] = 1
    stencil[2][1][1][5] = Fraction(1,2)
    stencil[2][2][1][5] = -1
    beta = {"lambda":[0,Fraction(sign,128)], "V":[1,0]}
    upper = [[grade[i][j] for i in range(6) for j in range(i,6)] for grade in gram]
    specs = {"gram": leaves(upper,terms), "stencil": leaves(stencil,terms),
             "beta": {k:leaves(v,terms) for k,v in beta.items()}}
    angular = {"gram": leaves(gram,fixed), "stencil": leaves(stencil,fixed),
               "beta": {k:leaves(v,fixed) for k,v in beta.items()}}
    pre = {"Q":leaves(gram[0],str), "Q_inverse":leaves(gram[0],str), "row_sum_bounds":["0"]*6, "eta":"0"}

    # Explicit polynomials multiplying a0, a0', a0'' exercise all five a0 grades.
    f0 = [[-400*b, -800, -50, -400, -100, 0], [-400*b, -2800, -50, -800, -100, 0],
          [-400*b, -5200, -50, -1300, -100, 0]]
    a0 = [exact_solve([0,0,0,0,0,-400]) for _ in range(5)]
    a1 = [exact_solve([2*value for value in row]) for row in f0]
    # The second forcing has zero last component; a1=2*f0 for these profiles.
    f1 = [[0,-25], [-800*b*sign,-50]]

    def physical_residual(l0,l1,v0,v1):
        wl = [Fraction(9,4)*l0, 3*l0+Fraction(9,4)*l1]
        wv = [Fraction(27,8)*v0, Fraction(27,4)*v0+Fraction(27,8)*v1]
        delta = [wl[0], wl[1]-beta["lambda"][1]*wv[0]]
        return {"w_lambda":wl, "w_V":wv, "delta_lambda":delta}

    r0 = physical_residual(f0[0][0],f0[1][0],f0[0][2],f0[1][2])
    r1 = physical_residual(f1[0][0],f1[1][0],f1[0][1],f1[1][1])
    u,du = r0["delta_lambda"]
    v,dv = r1["delta_lambda"]
    data = {"specs": specs, "moments":[{"n":0,"k":0,"interval":fixed(1)}], "angular": angular,
            "preconditioner":pre, "solve_a0":a0, "f0":leaves(f0,fixed),
            "residual0":{k:leaves(v,fixed) for k,v in r0.items()}, "solve_a1":a1, "f1":leaves(f1,fixed),
            "residual1":{k:leaves(v,fixed) for k,v in r1.items()}, "omega":fixed(u*dv-du*v)}
    return {"method_id":runner.METHOD, "point":runner.POINT.copy(), **runner.LIMITS, "status":"passed",
            "failure_mode":None, "omega_sign":sign, "second_condition_independence_certified":True,
            "labels":runner.LABELS.copy(), "scope":runner.SCOPE.copy(), "input_sha256":hashes,
            "dependencies":copy.deepcopy(runner.DEPENDENCIES),
            "runtime":{"python_version":"3.12.1", "python_version_info":{"major":3,"minor":12,"micro":1},
                       "sys_version":"3.12.1 fixture","sympy_version":"1.14.0","python_executable":"/mock/python"},
            "manufactured_controls":{"case_count":8,"cases":[{"name":name,"passed":True}
                                                            for name in runner.CONTROL_NAMES]}, "evidence":data}


def synthetic_first_residual(data, target):
    """Force the old residual near either edge of its band; recompute its whole available prefix."""
    # The sign-zero fixture has beta_lambda=beta_V'=0.  All intervals
    # below remain dyadic after multiplication by the factors 400 and 900.
    b = -target / 900
    scale = 2**128
    lo,hi = Fraction(b*scale//1,scale), Fraction(-(-b*scale//1),scale)
    data["specs"]["stencil"][0][0][0][5] = terms(b)
    data["angular"]["stencil"][0][0][0][5] = [str(lo),str(hi)]
    for row in data["f0"]:
        row[0] = [str(-400*hi),str(-400*lo)]
    wl = [[str(-900*hi),str(-900*lo)],[str(-2100*hi),str(-2100*lo)]]
    data["residual0"]["w_lambda"] = wl
    data["residual0"]["delta_lambda"] = copy.deepcopy(wl)


def unresolved_fixture(reason):
    cert = manufactured_certificate({},0)
    cert.update(status="unresolved", second_condition_independence_certified=False,
                failure_mode=reason, omega_sign=None)
    data = cert["evidence"]
    pre = data["preconditioner"]
    if reason == "moment_tail_inconclusive":
        data["specs"]["gram"][0][0][0]["k"] = 225
        last = "specs"
    elif reason == "beta_V_unseparated":
        data["specs"]["beta"]["V"][0] = []
        data["angular"]["beta"]["V"][0] = fixed(0)
        last = "angular"
    elif reason == "singular_midpoint":
        data["specs"]["gram"][0][0] = []
        data["angular"]["gram"][0][0][0] = fixed(0)
        pre["Q"][0][0] = "0"
        pre.update(Q_inverse=None, eta=None, row_sum_bounds=None)
        last = "preconditioner"
    elif reason == "neumann_bound_not_strict":
        tiny = Fraction(1,2**129)
        data["specs"]["gram"][0][0] = terms(tiny)
        data["angular"]["gram"][0][0][0] = ["0",str(2*tiny)]
        pre["Q"][0][0] = str(tiny)
        pre["Q_inverse"][0][0] = str(1/tiny)
        pre.update(eta="1",row_sum_bounds=["1"]+["0"]*5)
        last = "preconditioner"
    elif reason == "old_delta0_unseparated":
        synthetic_first_residual(data, Fraction(-5292,1000))
        last = "residual0"
    elif reason == "omega_unseparated":
        last = "omega"
    else:
        raise AssertionError(reason)
    for key in runner.EVIDENCE_KEYS[runner.EVIDENCE_KEYS.index(last)+1:]:
        data[key] = None
    return cert


def progress_bytes(digest, last="wronskian"):
    phases = [("input_verification","input"), ("gram_jets","entry"), ("einstein_stencils","entry"),
              ("manufactured_controls","control"), ("moment_enclosures","moment"), ("first_projection","solve"),
              ("first_curvature","point"), ("second_projection","solve"), ("wronskian","point")]
    index = next(i for i,(name,_) in enumerate(phases) if name==last)
    events = []
    for phase,unit in phases[:index+1]+[("final_export","file")]:
        for step,state in enumerate(("begin","end")):
            event = dict(phase=phase,unit=unit,state=state,step=step,of=1,m={},elapsed_seconds=0.05*len(events))
            if phase=="final_export" and state=="end":
                event["output_sha256"] = digest
            events.append(("::orx:: "+json.dumps(event)+"\n").encode())
    return b"".join(events)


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
        self.progress = progress_bytes(runner.sha(self.certificate))
        self.child.stdout = io.BytesIO(self.progress)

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
        self.child.stdout = io.BytesIO(self.progress+b"stage\nlast")
        self.console.side_effect = lambda fd, data: 1   # partial writes
        evidence, _ = self.supervise()
        self.assertEqual(evidence["status"], "passed")
        self.assertEqual(evidence["group_disposition"]["status"], "empty")
        self.assertEqual((self.out / "verification.log").read_bytes(), self.progress+b"stage\nlast")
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
        self.assertEqual(evidence["metrics"]["second_condition_independence_certified"], 0)
        self.assertNotIn("omega_sign", evidence["metrics"])

    def test_zero_exit_observed_after_deadline_fails(self):
        with patch.object(runner.time, "monotonic", side_effect=[0, 11, 11]):
            evidence, _ = self.supervise()
        self.assertEqual(evidence["exit_code"], 0)
        self.assertEqual(evidence["stop_reason"], "wall budget reached")
        self.assertEqual(evidence["metrics"]["second_condition_independence_certified"], 0)

    def read_mock(self, obj):
        self.certificate.write_text(json.dumps(obj))
        return runner.read_certificate(self.certificate, {})

    def test_both_actual_signs_accepted(self):
        for sign in (-1, 1):
            _, status, metrics = self.read_mock(manufactured_certificate({}, sign))
            self.assertEqual((status, metrics["omega_sign"]), ("passed", sign))

    def test_rejects_inconsistent_evidence(self):
        cases = [
            (("status",), "unresolved"), (("second_condition_independence_certified",), 1),
            (("runtime","python_version"), "3.11.1"), (("runtime","python_version_info","micro"), True),
            (("runtime","sympy_version"), "other"), (("runtime","sys_version"), "3.12.2 fixture"),
            (("entry_rounding_bits",), 127), (("moment_terms",), 25), (("point","r"), "2"),
            (("omega_sign",), True), (("scope","nonzero_all_orders_data_established"), True),
            (("input_sha256",), {"checker":"changed"}), (("failure_mode",), "singular_midpoint"),
            (("manufactured_controls","cases",3,"name"), "duplicate"), (("manufactured_controls","cases",7,"passed"), 1),
        ]
        data_cases = [
            (("specs","gram",0,0,0,"k"), True), (("specs","gram",0,0,0,"n"), -1),
            (("specs","gram",4), []), (("specs","gram",0,0,0,"coefficient"), "1/1"),
            (("specs","stencil",0,0,0), []), (("specs","stencil",2,2,2,0), [{"n":0,"k":0,"coefficient":"0"}]),
            (("specs","beta","V"), []), (("moments",0,"interval"), ["0","1"]), (("moments",0,"k"), 1),
            (("angular","gram",0,4,1),fixed(2)), (("angular","gram",4,2,2),fixed(1)),
            (("angular","stencil",1,0,3,5),fixed(0)), (("preconditioner","Q",0,1),"1"),
            (("preconditioner","Q_inverse",0,1),"1"), (("preconditioner","row_sum_bounds",0),"1"),
            (("preconditioner","eta",),"1"), (("solve_a0",0,"center",0),"1"), (("solve_a0",1,"residual",0),fixed(1)),
            (("solve_a0",2,"preconditioned_residual",0),fixed(1)), (("solve_a0",3,"correction_radius",),"1"),
            (("solve_a0",4,"solution",0),fixed(1)), (("f0",1,3),fixed(-400)), (("f0",2,1), fixed(-2400)),
            (("residual0","w_lambda",1),fixed(1)), (("residual0","delta_lambda",0), fixed(-5)),
            (("solve_a1",1,"rhs",0),fixed(1)), (("solve_a1",2,"center",0),"1"),
            (("f1",0), [fixed(0)]*6), (("f1",1,1),fixed(-25)),
            (("residual1","w_V",1),fixed(1)), (("residual1","delta_lambda",1),fixed(0)), (("omega",),fixed(0)),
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

    def test_old_residual_failures_and_both_open_band_edges(self):
        for value in (1,0,-6,Fraction(-5290,1000),Fraction(-5293,1000)):
            obj = unresolved_fixture("old_delta0_unseparated")
            synthetic_first_residual(obj["evidence"], Fraction(value))
            with self.subTest(value=value), self.assertRaisesRegex(ValueError,"contradicts authenticated"):
                self.read_mock(obj)
        for edge in (Fraction(-5292,1000), Fraction(-5291,1000)):
            obj = unresolved_fixture("old_delta0_unseparated")
            synthetic_first_residual(obj["evidence"],edge)
            self.assertEqual(self.read_mock(obj)[1], "unresolved")

    def test_zero_terms_repeats_and_order_are_legal(self):
        obj = manufactured_certificate({})
        obj["evidence"]["specs"]["gram"][0][0] = terms(2) + [{"n":0,"k":0,"coefficient":"0"}] + terms(-1)
        self.assertEqual(self.read_mock(obj)[1],"passed")

    def test_all_higher_gram_grades_in_same_triangular_solve(self):
        # First diagonal entry of Gamma(t) is 1+2t+3t^2+4t^3+5t^4 and
        # the prescribed solution has first coordinate 1+t+t^2+t^3+t^4.
        gram = [[[runner.as_interval(int(i==j)) for j in range(6)] for i in range(6)]]
        for grade in range(1,5):
            gram.append([[runner.as_interval(grade+1 if i==j==0 else 0)
                          for j in range(6)] for i in range(6)])
        forcing = [[runner.as_interval(v)] + [runner.as_interval(0)]*5 for v in (1,3,6,10,15)]
        inv = [[Fraction(int(i==j)) for j in range(6)] for i in range(6)]
        records = [exact_solve([1,0,0,0,0,0]) for _ in range(5)]
        expected = [[runner.as_interval(v) for v in (1,0,0,0,0,0)]]*5
        self.assertEqual(runner.solve_grades(records,forcing,gram,inv,Fraction(0)), expected)
        gram[3][0][0] = runner.as_interval(3)
        with self.assertRaises(ValueError):
            runner.solve_grades(records,forcing,gram,inv,Fraction(0))

    def test_physical_powers_and_both_beta_grades(self):
        pt = runner.as_interval
        f = [[pt(2),pt(3)],[pt(5),pt(7)]]
        r = runner.residual_jet(f,{"lambda":[pt(3),pt(5)],"V":[pt(7),pt(11)]},vector_row=1)
        wl = [Fraction(9,2),Fraction(69,4)]
        wv = [Fraction(81,8),Fraction(351,8)]
        self.assertEqual(r["w_lambda"],list(map(pt,wl)))
        self.assertEqual(r["w_V"],list(map(pt,wv)))
        self.assertEqual(r["delta_lambda"][1], pt(7*wl[1]+11*wl[0]-3*wv[1]-5*wv[0]))

    def test_log_rejects_wrong_pairs_and_digests(self):
        original = self.progress.splitlines(keepends=True)
        variants = [original[:-1], original+[original[-1]], original[:4]+original[5:],
                    [original[1],original[0],*original[2:]],
                    original[:-1]+[original[-1].replace(runner.sha(self.certificate).encode(),b"0"*64)],
                    original[:-1]+[b"::orx:: not JSON\n"],
                    [original[0].replace(b'"m": {}', b'"m": {"omega_sign": 1}'),*original[1:]]]
        for lines in variants:
            with self.subTest(example=lines[-1][:60]):
                log = self.out/"fixture.log"
                log.write_bytes(b"".join(lines))
                with self.assertRaises(ValueError):
                    runner.read_certificate(self.certificate,{},log)

    def test_failed_progress_is_structural_in_lifecycle(self):
        self.child.stdout = io.BytesIO(self.progress.splitlines(keepends=True)[0])
        record,_ = self.supervise()
        self.assertEqual(record["status"],"failed")
        self.assertEqual(record["stop_reason"],"terminal certificate validation failed")
        self.assertEqual(record["metrics"]["second_condition_independence_certified"],0)
        self.assertEqual(json.loads((self.out/"terminal-evidence.json").read_bytes())["status"],"failed")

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

    def test_nonzero_componentwise_correction(self):
        # First Gram entry [3/4,5/4] gives eta=1/4; b[0]=1.
        gram = [[runner.as_interval(int(i==j)) for j in range(6)] for i in range(6)]
        gram[0][0] = runner.Interval(Fraction(3,4),Fraction(5,4))
        q = [[str(int(i==j)) for j in range(6)] for i in range(6)]
        inv, eta = runner.preconditioner({"Q":q,"Q_inverse":q,"eta":"1/4","row_sum_bounds":["1/4"]+["0"]*5},gram)
        rhs = [runner.as_interval(int(i==0)) for i in range(6)]
        def round_pair(lo,hi):
            scale = 2**128
            return [str(Fraction(lo*scale//1,scale)), str(Fraction(-(-hi*scale//1),scale))]
        record = {"rhs":[fixed(1)]+[fixed(0)]*5,"center":["1"]+["0"]*5,
                  "residual":[["-1/4","1/4"]]+[fixed(0)]*5,"correction_radius":"1/3",
                  "preconditioned_residual":[["-1/4","1/4"]]+[fixed(0)]*5,
                  "solution":[round_pair(Fraction(2,3),Fraction(4,3))]+[round_pair(-Fraction(1,3),Fraction(1,3))]*5}
        runner.validate_solve(record,rhs,gram,inv,eta)
        record["correction_radius"] = "1/4"
        with self.assertRaises(ValueError):
            runner.validate_solve(record,rhs,gram,inv,eta)

    def test_all_unresolved_prefixes_and_causes(self):
        reasons = ("moment_tail_inconclusive","beta_V_unseparated","singular_midpoint","neumann_bound_not_strict",
                   "old_delta0_unseparated","omega_unseparated")
        for reason in reasons:
            with self.subTest(reason=reason):
                cert = unresolved_fixture(reason)
                _,status,metrics = self.read_mock(cert)
                self.assertEqual(status,"unresolved")
                last = {"moment_tail_inconclusive":"moment_enclosures", "beta_V_unseparated":"moment_enclosures",
                        "singular_midpoint":"first_projection","neumann_bound_not_strict":"first_projection",
                        "old_delta0_unseparated":"first_curvature","omega_unseparated":"wronskian"}[reason]
                log = self.out/"prefix.log"
                log.write_bytes(progress_bytes(runner.sha(self.certificate),last))
                self.assertEqual(runner.read_certificate(self.certificate,{},log)[1],"unresolved")
                if last != "wronskian":
                    log.write_bytes(progress_bytes(runner.sha(self.certificate)))
                    with self.assertRaises(ValueError):
                        runner.read_certificate(self.certificate,{},log)
                self.assertEqual(metrics["scientific_unresolved"],1)
                self.assertNotIn("omega_sign",metrics)
                for field,value in (("omega_sign",1),("failure_mode","wrong"),("second_condition_independence_certified",True)):
                    with self.assertRaises(ValueError):
                        self.read_mock(dict(cert, **{field:value}))
                missing = next((k for k,v in cert["evidence"].items() if v is None),None)
                if missing:
                    cert["evidence"][missing] = {}
                    with self.assertRaises(ValueError):
                        self.read_mock(cert)

    def test_clean_unresolved_zero_exit_and_marker(self):
        self.certificate.write_text(json.dumps(unresolved_fixture("omega_unseparated")))
        self.child.stdout = io.BytesIO(progress_bytes(runner.sha(self.certificate)))
        execution, _ = self.supervise()
        self.assertEqual(execution["status"], "unresolved")
        self.assertEqual(execution["exit_code"], 0)
        self.assertEqual(execution["metrics"], {"second_condition_independence_certified": 0, "scientific_unresolved": 1,
                         "manufactured_case_count": 8, "scientific_invocations": 1})
        marker = json.loads((self.out / "terminal-evidence.json").read_bytes())
        self.assertEqual(marker["status"], "unresolved")
        self.assertEqual(marker["metrics_sha256"], runner.sha(self.out / "metrics.json"))
        self.assertEqual(marker["execution_sha256"], runner.sha(self.out / "execution.json"))


    def test_post_run_hash_change_invalidates_unresolved(self):
        self.certificate.write_text(json.dumps(unresolved_fixture("omega_unseparated")))
        self.child.stdout = io.BytesIO(progress_bytes(runner.sha(self.certificate)))
        self.record["source_sha256_before"] = {"missing-frozen-file": "a"*64}
        execution, _ = self.supervise()
        self.assertEqual(execution["status"], "failed")
        self.assertEqual(execution["stop_reason"], "supervisor cleanup failed")
        self.assertEqual(execution["metrics"]["second_condition_independence_certified"], 0)
        self.assertNotIn("scientific_unresolved", execution["metrics"])
        self.assertEqual(json.loads((self.out / "terminal-evidence.json").read_bytes())["status"], "failed")

    def test_child_structural_failure_ignores_even_a_pass_shaped_file(self):
        self.child.poll.return_value = self.child.returncode = 2
        execution, _ = self.supervise()
        self.assertEqual(execution["status"], "failed")
        self.assertEqual(execution["exit_code"], 2)
        self.assertNotIn("scientific_status", execution)
        self.assertEqual(execution["metrics"]["second_condition_independence_certified"], 0)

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
            self.assertEqual(metrics["second_condition_independence_certified"], 1)
            self.assertEqual(metrics["omega_sign"], -1)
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
        self.assertEqual(evidence["metrics"]["second_condition_independence_certified"], 0)

    def test_existing_terminal_json_is_preserved(self):
        path = self.out / "standalone.json"
        runner.save_json(path, {"value": 1})
        with self.assertRaises(FileExistsError):
            runner.save_json(path, {"value": 2})
        self.assertEqual(json.loads(path.read_text()), {"value": 1})
        self.assertFalse(path.with_suffix(".json.tmp").exists())

    def test_console_backpressure_preserves_archived_log(self):
        self.console.side_effect = BlockingIOError("console reader stalled")
        self.child.stdout = io.BytesIO(self.progress+b"archived regardless of console\n" * 1024)
        evidence, _ = self.supervise()
        self.assertEqual(evidence["status"], "passed")
        self.assertEqual(evidence["relay_errors"], [])
        self.assertEqual((self.out / "verification.log").read_bytes(),
                         self.progress+b"archived regardless of console\n" * 1024)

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
                         [str(frozen / "check_second_condition.py"), "--config",
                          str(frozen / "run-config.json"), "--output", str(out / runner.CERTIFICATE)])
        self.assertEqual(record["checker_input_sha256"],
                         {**{k: item["sha256"] for k,item in self.config["dependencies"].items()},
                          "config": runner.sha(frozen / "run-config.json"), "checker": runner.sha(frozen / "check_second_condition.py")})
        self.assertEqual(env["PYTHONOPTIMIZE"], "0")
        for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                    "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS", "MKL_NUM_THREADS"):
            self.assertEqual(env[key], "1")
        errors = []
        runner.check_hashes_after(out, record, errors)
        self.assertEqual(errors, [])
        self.assertEqual(record["source_sha256_before"], record["source_sha256_after"])
        self.assertEqual(record["source_sha256_before"], record["source_snapshot_sha256_after"])
        (out / "sources" / self.config["dependencies"]["point_pass"]["path"]).write_bytes(b"changed copy")
        (self.here / "check_second_condition.py").write_bytes(b"changed original")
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
        self.assertNotIn("omega_sign", evidence["metrics"])
        return evidence["supervisor_error"]

    def test_report_mismatch_cannot_dispatch(self):
        (self.root / self.config["dependencies"]["point_pass"]["path"]).write_bytes(b"wrong report")
        self.assertIn("pin mismatch", self.check_preflight_failure())

    def test_modified_source_cannot_dispatch(self):
        (self.here / "check_second_condition.py").write_bytes(b"wrong source")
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
