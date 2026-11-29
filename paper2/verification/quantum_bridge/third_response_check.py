"""Tracked single-grid execution pilot for original u3 and W2 responses.

The completed parent establishes first-response samples/refinements. This
child reuses that route, assembles F3/r from computed first fields, and attempts
their explicit inverses. One second-response grid is not convergence evidence.
All completed events are flushed to a JSONL ledger; the result stores its hash
and complete stage summaries. No event history is retained twice in memory.
"""

import ast
from datetime import datetime, timezone
from fractions import Fraction as F
import hashlib
import json
from math import fsum, isfinite, sqrt
import os
from pathlib import Path
import platform
import resource
import signal
import sys
import time
import traceback

from run import report
from higher_local_geometry import local_geometry, compare_legacy
from reduced_gaunt_exact import add, gaussian_moment, tensor_square
from reduced_gaunt_vertices import tensor_from_labels
from gaussian_radial_reference import GaussianRadialSource
from spherical_green_reference import RadialGrid, OriginSeries, ExteriorSource
from spherical_york_reference import WorkBudget, ScalarSourceSpec, solve_scalar_source, solve_york_source
from solid_harmonic_reference import AngularGrid
from sixth_reference_points import UnreducedPointOracle
from sixth_reference_point_controls import run_reference_point_controls
from sixth_unreduced_controls import run_unreduced_algebra_controls
from localized_exterior_controls import run_localized_exterior_controls
from third_response_diagnostic_controls import run_diagnostic_controls
from unreduced_third_sources import prepare_third_sources
from third_response_diagnostics import (DiagnosticWork, raw_grid_pde,
    scalar_correction_bounds, full_inside_exterior_transfer, combine_york_correction_bounds)


ROOT = Path(__file__).resolve().parent
REFERENCE_SHA = "f8f97e778d2caecce417a6e1cc55a1f122abb1894b425ed545c719dacb4c37cb"
SOURCE_FILES = (
    "third_response_check.py", "third_response_diagnostics.py", "third_response_diagnostic_controls.py",
    "sixth_reference_points.py", "sixth_reference_point_controls.py", "sixth_unreduced_algebra.py",
    "sixth_unreduced_controls.py", "spherical_origin_reference.py", "unreduced_third_sources.py",
    "localized_exterior_reference.py", "localized_exterior_controls.py", "gaussian_radial_reference.py",
    "spherical_york_reference.py", "spherical_green_reference.py", "solid_harmonic_reference.py",
    "kelvin_exterior_reference.py", "higher_local_geometry.py", "reduced_gaunt_exact.py",
    "reduced_gaunt_vertices.py", "york_operator_fields.py", "run.py", "third_response_first_reference.json")


def _flat(tree):
    if isinstance(tree, (tuple, list)):
        return tuple(value for row in tree for value in _flat(row))
    value = float(tree)
    if not isfinite(value):
        raise ArithmeticError("Nonfinite comparison value")
    return (value,)


def _comparison(actual, reference, tolerance):
    left, right = _flat(actual), _flat(reference)
    if len(left) != len(right) or not left:
        raise ValueError("Comparison shapes must agree and be nonempty")
    errors = [abs(a-b)/max(1.0, abs(b)) for a, b in zip(left, right)]
    return {"actual": actual, "reference": reference, "scaled_errors": errors,
            "maximum": max(errors), "tolerance": tolerance, "passed": max(errors) <= tolerance}


def _bound_comparison(bounds, center, atol, rtol):
    bounds, center = _flat(bounds), _flat(center)
    if len(bounds) != len(center) or any(x < 0 for x in bounds):
        raise ValueError("Nonnegative bound shape must match the measured contribution")
    budgets = [atol+rtol*abs(x) for x in center]
    ratios = [b/t for b, t in zip(bounds, budgets)]
    return {"bounds": bounds, "central_values": center, "budgets": budgets,
            "maximum_budget_ratio": max(ratios), "passed": all(b <= t for b, t in zip(bounds, budgets)),
            "acceptance_is_for_this_partial_contribution_only": True}


def _poly_record(poly):
    return [{"powers": list(p), "coefficient": str(c)} for p, c in sorted(poly.items())]


def _settings(config, expected_calculation="original_third_response_pilot"):
    if config.get("calculation") != expected_calculation:
        raise ValueError("Unexpected third-response calculation selector")
    source_intervals = config.get("source_intervals")
    allowed_intervals = (128, 256) if expected_calculation == "collected_third_response_pilot" else (128,)
    if type(source_intervals) is not int or source_intervals not in allowed_intervals:
        raise ValueError("This pilot requires a declared source grid in "+str(allowed_intervals))
    fixed = {"radius": 4, "origin_radius": .5, "first_intervals": 1024,
             "source_intervals": source_intervals, "origin_degree": 24,
             "first_sphere": [8, 16], "source_sphere": [15, 30], "second_sphere": [16, 32],
             "source_bands": {"F3": 12, "r": 13, "guard": 14}, "second_h_lmax": 14,
             "second_guard_lmax": 15}
    for key, expected in fixed.items():
        if config.get(key) != expected:
            raise ValueError("This declared single-grid pilot requires "+key+"="+str(expected))
    for key in ("first_value_tolerance", "first_component_tolerance", "reproduction_tolerance",
                "support_tolerance", "raw_pde_tolerance", "nominal_bound_atol", "nominal_bound_rtol",
                "inherited_bound_atol", "inherited_bound_rtol"):
        if isinstance(config[key], bool) or not isfinite(float(config[key])) or float(config[key]) <= 0:
            raise ValueError("Every pilot tolerance must be finite and positive")
    for key in ("wall_limit_seconds", "memory_limit_bytes", "max_checkpoint_bytes", "max_diagnostic_operations"):
        if type(config[key]) is not int or config[key] <= 0:
            raise ValueError("Positive bounded resource declarations required")
    required = {"max_fd_unknowns", "max_point_evaluations", "max_exact_products", "max_stored_values",
                "max_cartesian_calls", "max_projection_products"}
    if set(config["shared_work_caps"]) != required:
        raise ValueError("All cumulative field work caps must be explicit")
    if len(config["point_control_points"]) != 3:
        raise ValueError("The point-control plan requires three declared points")
    return fixed


def main(config, *, expected_calculation="original_third_response_pilot",
         exterior_factory=None, additional_controls=(), additional_source_files=(),
         progress_observer=None, additional_final_checks=()):
    """Run the original chain, with explicit optional exterior/control hooks.

    Each additional control is (phase_name, group_count, runner, completion_stage).
    Its completed groups enter the same required-check ledger as legacy controls.
    The optional observer receives a detached serialized snapshot and the active
    phase after the durable event is written; it must not perform scientific work.
    Final hooks inspect retained metadata only and return concrete required rows.
    Default arguments retain the original source and inverse route.
    """
    started = time.monotonic()
    output = ROOT/"output/third_response_results.json"
    events_path = ROOT/"output/third_response_checkpoints.jsonl"
    output.parent.mkdir(parents=True, exist_ok=True)
    result = {"source_commit": os.environ.get("ORX_COMMIT"), "run": os.environ.get("ORX_RUN_ID"),
              "configuration": config, "python": sys.version, "platform": platform.platform(),
              "status": "preparing", "suites": {}, "checks": [],
              "accuracy_certified": False, "second_response_convergence_established": False,
              "independent_mixed_functional_validation": False, "four_point_evaluated": False,
              "scope": "Single-grid original u3/W2 execution and partial diagnostics for the fixed ten-mode reduction-first candidate"}
    counts = {"required_completed": 0, "required_failed": 0, "algebra_groups": 0,
              "localized_groups": 0, "diagnostic_groups": 0, "point_groups": 0, "source_shells": 0}
    extra_stages = {}
    phase, memory_cap, ledger_bytes, event_count = "preparing", None, 0, 0
    ledger_hash = hashlib.sha256()
    old_handler = signal.getsignal(signal.SIGALRM)
    budget = oracle = prep = None

    def checkpoint():
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        result.update(wall_seconds=time.monotonic()-started,
                      peak_rss_bytes=int(rss if sys.platform == "darwin" else 1024*rss), counts=dict(counts))
        result["checkpoint_ledger"] = {"path": events_path.name, "events": event_count,
            "bytes": ledger_bytes, "sha256": ledger_hash.hexdigest(), "complete_events_flushed_before_continuing": True}
        if budget is not None:
            result["work"] = budget.snapshot()
        if oracle is not None:
            result["oracle_statistics"] = oracle.statistics()
        if prep is not None:
            result["source_work"] = prep["work_statistics"]()
        tmp = output.with_suffix(".tmp")
        tmp.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
        tmp.replace(output)

    def required(row):
        if row.get("acceptance_required", True):
            counts["required_completed"] += 1
            counts["required_failed"] += int(not row["passed"])

    with events_path.open("wb") as ledger:
        def progress(event):
            nonlocal ledger_bytes, event_count
            # Serialization is the snapshot: subsequent mutations cannot alter
            # the event already retained on disk or printed in the run log.
            line = json.dumps({"phase": phase, **event}, allow_nan=False, separators=(",", ":"))
            data = (line+"\n").encode()
            if ledger_bytes+len(data) > config["max_checkpoint_bytes"]:
                raise RuntimeError("Declared checkpoint-byte cap exceeded")
            ledger.write(data)
            ledger.flush()
            ledger_hash.update(data)
            ledger_bytes += len(data)
            event_count += 1
            stage = event.get("stage", "")
            row = event.get("control_result", event.get("row"))
            if stage == "third_sources_failed_check":
                row = event["check"]
            if row is not None and "passed" in row:
                required(row)
            groups = {"unreduced_algebra_control_complete": "algebra_groups",
                      "localized_control_completed": "localized_groups",
                      "diagnostic_control_completed": "diagnostic_groups",
                      "point_control_complete": "point_groups"}
            groups.update({stage: counter for stage, (owner, counter) in extra_stages.items()
                           if owner == phase})
            if stage in groups:
                counts[groups[stage]] += 1
                report(step=counts[groups[stage]])
            elif stage == "third_sources_shell":
                counts["source_shells"] += 1
                report(step=counts["source_shells"])
            elif stage == "third_sources_completed":
                for check in event["source_result"]["checks"]:
                    required(check)
            # Expected synthetic provider rejection events are retained intact.
            # They contain failure_result, not a failed scientific control row.
            print("THIRD PROGRESS "+line, flush=True)
            if (row is not None and "passed" in row) or stage == "third_sources_completed":
                report(m={"third_required_completed": counts["required_completed"],
                          "third_required_failed": counts["required_failed"]})
            if progress_observer is not None:
                progress_observer(json.loads(line), phase)
            rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            rss_bytes = int(rss if sys.platform == "darwin" else 1024*rss)
            if memory_cap is not None and rss_bytes > memory_cap:
                raise MemoryError("Declared sampled memory ceiling exceeded")

        def row(name, passed=None, **details):
            item = {"name": name, "acceptance_required": True, **details}
            item["passed"] = bool(details.get("passed") if passed is None else passed)
            result["checks"].append(item)
            progress({"stage": "third_pilot_check", "row": item})
            return item["passed"]

        def gate(passed, message):
            checkpoint()
            if not passed:
                raise AssertionError(message+"; complete prior events retained")

        def timeout(signum, frame):
            raise TimeoutError("Declared third-response wall-clock limit reached")

        try:
            _settings(config, expected_calculation)
            if exterior_factory is not None and not callable(exterior_factory):
                raise TypeError("exterior_factory must be callable")
            if progress_observer is not None and not callable(progress_observer):
                raise TypeError("progress_observer must be callable")
            if (not isinstance(additional_final_checks, (tuple, list)) or
                len(additional_final_checks) > 4 or any(not callable(hook) for hook in additional_final_checks)):
                raise ValueError("At most four metadata-only final hooks are permitted")
            if not isinstance(additional_controls, (tuple, list)) or len(additional_controls) > 4:
                raise ValueError("At most four explicit additional control suites are permitted")
            reserved_phases = {"unreduced_algebra", "localized_controls", "transfer_controls",
                               "geometry_and_oracle", "point_controls", "first_responses",
                               "first_reproduction", "third_source_assembly", "third_responses",
                               "raw_grid_diagnostics", "response_error_diagnostics", "final_checks"}
            reserved_stages = {"unreduced_algebra_control_complete", "localized_control_completed",
                               "diagnostic_control_completed", "point_control_complete"}
            for item in additional_controls:
                if not isinstance(item, (tuple, list)) or len(item) != 4:
                    raise ValueError("Additional controls require phase,count,runner,completion_stage")
                name, total, runner, completion = item
                if (not isinstance(name, str) or not name or name in reserved_phases or
                    not isinstance(completion, str) or not completion or completion in reserved_stages or
                    completion in extra_stages or type(total) is not int or total <= 0 or not callable(runner)):
                    raise ValueError("Invalid or duplicate additional control declaration")
                reserved_phases.add(name)
                counter = name+"_groups"
                if counter in counts:
                    raise ValueError("Additional control counter collides with an existing counter")
                counts[counter] = 0
                extra_stages[completion] = (name, counter)
            if (not isinstance(additional_source_files, (tuple, list)) or len(additional_source_files) > 32 or
                any(not isinstance(name, str) or not name or Path(name).name != name
                    for name in additional_source_files)):
                raise ValueError("Additional source pins must be at most 32 local filenames")
            memory_cap = config["memory_limit_bytes"]
            deadline = datetime.fromisoformat(config["authorization_deadline_utc"].replace("Z", "+00:00"))
            wall = min(int(config["wall_limit_seconds"]-(time.monotonic()-started)),
                       int((deadline-datetime.now(timezone.utc)).total_seconds()))
            if wall <= 0:
                raise ValueError("No positive authorized execution window remains")
            result["effective_alarm_seconds_after_validation"] = wall
            signal.signal(signal.SIGALRM, timeout)
            signal.alarm(wall)
            reference_bytes = (ROOT/"third_response_first_reference.json").read_bytes()
            if hashlib.sha256(reference_bytes).hexdigest() != REFERENCE_SHA:
                raise ValueError("Pinned first-response comparison fixture changed")
            reference = json.loads(reference_bytes)
            result["reference_provenance"] = {k: reference[k] for k in ("source_run", "source_commit", "parent_result_sha256")}
            source_files = tuple(dict.fromkeys(SOURCE_FILES+tuple(additional_source_files)))
            result["source_hashes"] = {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in source_files}
            if (exterior_factory is not None or additional_controls or additional_source_files or
                progress_observer is not None or additional_final_checks or
                expected_calculation != "original_third_response_pilot"):
                result["extensions"] = {"exterior_factory_supplied": exterior_factory is not None,
                    "progress_observer_supplied": progress_observer is not None,
                    "expected_calculation": expected_calculation,
                    "metadata_final_hook_count": len(additional_final_checks),
                    "additional_controls": [{"phase": name, "required_groups": total, "completion_stage": stage}
                        for name, total, _, stage in additional_controls],
                    "additional_source_files": list(additional_source_files)}
            result["effective_wall_limit_seconds"] = wall
            budget = WorkBudget(**config["shared_work_caps"])
            diagnostic_work = DiagnosticWork(config["max_diagnostic_operations"])
            checkpoint()
            print("CONFIGURATION "+json.dumps(result, allow_nan=False), flush=True)

            for name, total, runner, counter in (
                ("unreduced_algebra", 18, run_unreduced_algebra_controls, "algebra_groups"),
                ("localized_controls", 6, run_localized_exterior_controls, "localized_groups"),
                ("transfer_controls", 5, run_diagnostic_controls, "diagnostic_groups")):
                phase = name
                report(phase=phase, step=0, of=total, unit="controls")
                result["suites"][phase] = runner(config, progress)
                gate(result["suites"][phase]["passed"] and counts[counter] == total, phase+" failed")

            for name, total, runner, completion in additional_controls:
                phase = name
                report(phase=phase, step=0, of=total, unit="controls")
                result["suites"][phase] = runner(config, progress)
                gate(result["suites"][phase]["passed"] and counts[extra_stages[completion][1]] == total,
                     phase+" failed")

            phase = "geometry_and_oracle"
            report(phase=phase, step=0, of=1, unit="directions")
            zero = [[F(0)]*3 for _ in range(3)]
            axis = [[-F(1, 2), F(0), F(0)], [F(0), -F(1, 2), F(0)], [F(0), F(0), F(1)]]
            xz = [[F(0), F(0), F(1)], [F(0), F(0), F(0)], [F(1), F(0), F(0)]]
            q, s = tensor_from_labels(axis, zero), tensor_from_labels(zero, xz)
            geometry = local_geometry(q, s, local_R_order=4, density_order=6, york_order=3, progress=progress)
            legacy = compare_legacy(q, s, geometry)
            s2, r2 = tensor_square(s), geometry["R"][2]
            polynomials = {"u": add(s2, r2, -1), "v": add(r2, s2, 7),
                           **{"b1_"+str(i): poly for i, poly in enumerate(geometry["b"][1])}}
            source_records = {name: _poly_record(poly) for name, poly in polynomials.items()}
            masses = {name: sum((c*gaussian_moment(p) for p, c in poly.items()), F(0))
                      for name, poly in {"R2": r2, "s2": s2,
                          **{"b1_"+str(i): p for i, p in enumerate(geometry["b"][1])}}.items()}
            expected = {"R2": -F(6237, 128), "s2": F(2079, 8), "b1_0": F(0), "b1_1": F(2079, 32), "b1_2": F(0)}
            ok = row("source_anchors", legacy["passed"] and masses == expected and source_records == reference["sources"],
                     legacy=legacy, normalized_masses={k: str(v) for k, v in masses.items()},
                     expected={k: str(v) for k, v in expected.items()}, sources=source_records,
                     archived_source_polynomials_identical=source_records == reference["sources"])
            gate(ok, "Raw geometry/source anchors failed")
            oracle = UnreducedPointOracle(q, s, geometry, progress=progress, **config["oracle_caps"])
            report(step=1)

            phase = "point_controls"
            report(phase=phase, step=0, of=30, unit="controls")
            result["suites"][phase] = run_reference_point_controls(oracle, config, progress)
            gate(result["suites"][phase]["passed"] and counts["point_groups"] == 30, "Point wiring controls failed")

            phase = "first_responses"
            report(phase=phase, step=0, of=3, unit="fields")
            grid = RadialGrid(4, 1024, (.5,))
            sphere = AngularGrid(7, 8, 16)
            pg = {name: GaussianRadialSource(poly, F(1), ell_max=4 if name in ("u", "v") else 5,
                    **config["first_provider_options"]) for name, poly in polynomials.items()}
            first_plan = {"fd_unknowns": (sum(len(x.mode_keys) for x in pg.values())+49)*1025,
                          "projection_products": 2*64*128*1026,
                          "point_evaluations": 128*1026, "cartesian_calls": 3*128*1026}
            progress({"stage": "first_fields_preflight", "planned": first_plan, "remaining": budget.snapshot()})
            if any(value > budget.remaining(key) for key, value in first_plan.items()):
                raise RuntimeError("Remaining cumulative work cannot cover first fields")
            def spec(name):
                source = pg[name]
                tail = source.exterior(grid.radius)
                origins = {}
                for mode in source.mode_keys:
                    rec = source.origin_data(*mode, degree=24, patch_radius=F(1, 2), derivative_order=4)
                    origins[mode] = OriginSeries(rec["patch_radius"], rec["coefficients"], rec["error_bounds_float_s"])
                return ScalarSourceSpec(source.sample(grid.radii), origins,
                    ExteriorSource(grid.radius, {}, tail.weighted_outer_bounds()),
                    residual_policy="exact_correction", residual_provider=tail,
                    provenance={"field": name, "beta": "1", "source": source.provenance(), "origin_degree": 24})
            first = {}
            for index, name in enumerate(("u", "v"), 1):
                first[name] = solve_scalar_source(grid, spec(name), inverse="C", budget=budget, progress=progress)
                report(step=index)
            first["W1"] = solve_york_source(grid, tuple(spec("b1_"+str(i)) for i in range(3)), sphere,
                h_lmax=6, guard_lmax=7, support_tolerance=config["support_tolerance"], budget=budget, progress=progress)
            result["first_fields"] = {name: field.diagnostics() for name, field in first.items()}
            report(step=3)
            checkpoint()

            phase = "first_reproduction"
            report(phase=phase, step=0, of=11, unit="points")
            targets = {(x["field"], tuple(x["point"])): x["jets"] for x in reference["comparison_targets"]}
            passed = True
            for index, (label, old) in enumerate(reference["reproduction"]["points"].items(), 1):
                point, side = ast.literal_eval(label)
                for name, field in first.items():
                    key = "W" if name == "W1" else name
                    actual = field.jet(point, order=2, side=side)
                    for quantity in ("value", "gradient", "hessian"):
                        tol = config["first_value_tolerance" if quantity == "value" else "first_component_tolerance"]
                        comparison = _comparison(actual[quantity], targets[key, point][quantity], tol)
                        passed &= row("first_reference_"+name+"_"+quantity, **comparison, point=point, side=side)
                        comparison = _comparison(actual[quantity], old[key][quantity], config["reproduction_tolerance"])
                        passed &= row("first_reproduction_"+name+"_"+quantity, **comparison, point=point, side=side)
                report(step=index)
            gate(passed, "First-field reproduction/reference check failed")

            phase = "third_source_assembly"
            source_intervals = config["source_intervals"]
            source_shells = source_intervals+3  # all radial nodes plus patch-right and R-right
            report(phase=phase, step=0, of=source_shells, unit="shells")
            source_grid = RadialGrid(4, source_intervals, (.5,))
            angular = AngularGrid(14, 15, 30)
            prep = prepare_third_sources(source_grid, angular, oracle=oracle, first_fields=first,
                first_pg_sources={"u": pg["u"], "v": pg["v"], "b1": tuple(pg["b1_"+str(i)] for i in range(3))},
                origin_degree=24, source_bands=config["source_bands"], tail_options=config["tail_options"],
                budget=budget, progress=progress,
                **({"exterior_factory": exterior_factory} if exterior_factory is not None else {}))
            result["third_sources"] = prep["records"]
            gate(prep["passed"] and prep["records"]["passed"] and counts["source_shells"] == source_shells,
                 "Third-source structural assembly failed")

            phase = "third_responses"
            report(phase=phase, step=0, of=2, unit="fields")
            second_sphere = AngularGrid(15, 16, 32)
            second_shells = source_intervals+2  # radial nodes plus the explicit patch-right trace
            plan = {"fd_unknowns": (source_intervals+1)*(len(prep["F3_spec"].samples)+sum(len(x.samples) for x in prep["r_specs"])+225),
                    "projection_products": 2*256*512*second_shells,
                    "point_evaluations": 512*second_shells, "cartesian_calls": 3*512*second_shells}
            progress({"stage": "third_inverse_preflight", "planned": plan, "remaining": budget.snapshot()})
            if any(value > budget.remaining(key) for key, value in plan.items()):
                raise RuntimeError("Remaining cumulative work cannot cover second responses")
            second = {}
            second["u3"] = solve_scalar_source(source_grid, prep["F3_spec"], inverse="C", budget=budget, progress=progress)
            result["second_fields"] = {"u3": second["u3"].diagnostics()}
            checkpoint()
            report(step=1)
            second["W2"] = solve_york_source(source_grid, prep["r_specs"], second_sphere,
                h_lmax=14, guard_lmax=15, support_tolerance=config["support_tolerance"], budget=budget, progress=progress)
            result["second_fields"]["W2"] = second["W2"].diagnostics()
            report(step=2)
            checkpoint()

            phase = "raw_grid_diagnostics"
            report(phase=phase, step=0, of=5, unit="fields")
            scalars = {"u3": second["u3"], **{"V2_"+str(i): field for i, field in enumerate(second["W2"].V)},
                       "chi2": second["W2"].chi}
            passed = True
            for index, (name, field) in enumerate(scalars.items(), 1):
                pde = raw_grid_pde(field, config["raw_pde_tolerance"], diagnostic_work)
                passed &= row("raw_PDE_"+name, **pde, units="Delta base + alpha stored source", role="single-grid residual diagnostic")
                report(step=index, m={"third_raw_pde_"+name: pde["maximum"]})
            gate(passed, "Single-grid independent stencil gate failed")

            phase = "response_error_diagnostics"
            probes = [((0., 0., 0.), None), ((.2, -.15, .1), None), ((.5, 0., 0.), "left"),
                      ((.5, 0., 0.), "right"), ((.7, -.3, .2), None), ((1.2, .6, -.4), None),
                      ((2., -1., .5), None), ((4., 0., 0.), "left"), ((4., 0., 0.), "right"), ((5., 0., 0.), None)]
            report(phase=phase, step=0, of=len(probes), unit="points")
            result["second_points"] = []
            passed = True
            for index, (point, side) in enumerate(probes, 1):
                radius = sqrt(fsum(x*x for x in point))
                values = {name: field.jet(point, order=2, side=side) for name, field in second.items()}
                item = {"point": point, "side": side, "fields": values,
                        "original_sources": prep["point_sources"](point, side=side)}
                result["second_points"].append(item)
                progress({"stage": "third_response_point_values", "point_result": item})
                # Query every scalar correction after actual Bh/Th propagation.
                direct = {}
                item["direct_provider_bounds"] = direct
                for name, field in scalars.items():
                    direct[name] = scalar_correction_bounds(field, point, radius, side,
                        3 if name == "chi2" else 2, diagnostic_work)
                    progress({"stage": "third_response_scalar_bound", "point": point, "side": side,
                              "field": name, "bound_result": direct[name]})
                dw = values["W2"]["gradient"]
                div = fsum(dw[i][i] for i in range(3))
                w_measured = {**values["W2"], "L0W": tuple(tuple(dw[i][j]+dw[j][i]
                    -(2*div/3 if i == j else 0) for j in range(3)) for i in range(3))}
                item["direct_W2_bounds"] = {}
                for kind in ("nominal", "inherited"):
                    atol, rtol = config[kind+"_bound_atol"], config[kind+"_bound_rtol"]
                    for name, field in scalars.items():
                        measured = field.jet(point, order=3 if name == "chi2" else 2, side=side)
                        for quantity in direct[name][kind]:
                            comparison = _bound_comparison(direct[name][kind][quantity], measured[quantity], atol, rtol)
                            passed &= row("direct_"+kind+"_"+name+"_"+quantity, **comparison, point=point, side=side,
                                          role="partial direct correction bound")
                    w_bounds = combine_york_correction_bounds([direct["V2_"+str(i)][kind] for i in range(3)],
                                                             direct["chi2"][kind], diagnostic_work)
                    item["direct_W2_bounds"][kind] = w_bounds
                    for quantity, bound in w_bounds.items():
                        comparison = _bound_comparison(bound, w_measured[quantity], atol, rtol)
                        passed &= row("direct_"+kind+"_W2_"+quantity, **comparison, point=point, side=side,
                                      role="partial direct York/L0 correction bound; interior propagation excluded")
                exact_r2 = sum(F.from_float(x)**2 for x in point)
                if exact_r2 < 16 or (exact_r2 == 16 and side != "right"):
                    transfer = full_inside_exterior_transfer(prep["providers"], point, F(4), diagnostic_work)
                    item["full_inside_exterior_transfer"] = transfer
                    for kind in ("nominal", "inherited"):
                        for name in ("u3", "W2"):
                            for quantity in ("value", "gradient", "hessian"):
                                comparison = _bound_comparison(transfer[kind][name][quantity], values[name][quantity],
                                    config[kind+"_bound_atol"], config[kind+"_bound_rtol"])
                                passed &= row("full_inside_"+kind+"_"+name+"_"+quantity, **comparison,
                                    point=point, side=side, role="partial full continuum exterior-source bound")
                progress({"stage": "third_response_point_result", "point_result": item})
                report(step=index)
                checkpoint()
            gate(passed, "A propagated partial response-error gate failed")

            phase = "final_checks"
            report(phase=phase, step=0, of=1, unit="reports")
            result["diagnostic_work"] = diagnostic_work.snapshot()
            result["provider_statistics"] = {name: source.statistics() for name, source in pg.items()}
            result["localized_provider_statistics"] = {name: provider.statistics() for name, provider in prep["providers"].items()}
            final_row_count = 0
            for hook in additional_final_checks:
                final_rows = hook()
                if (not isinstance(final_rows, (tuple, list)) or not final_rows or
                    final_row_count+len(final_rows) > 16):
                    raise ValueError("Metadata final hooks require at most sixteen concrete rows in total")
                for final_row in final_rows:
                    if (not isinstance(final_row, dict) or not isinstance(final_row.get("name"), str) or
                        not final_row["name"] or type(final_row.get("passed")) is not bool):
                        raise ValueError("Metadata final rows require a name and a boolean passed value")
                    final_row = json.loads(json.dumps(final_row, allow_nan=False))
                    details = {k: v for k, v in final_row.items() if k not in ("name", "passed", "acceptance_required")}
                    passed = row(final_row["name"], passed=final_row["passed"], **details)
                    final_row_count += 1
                    gate(passed, final_row["name"]+" failed")
            gate(counts["required_failed"] == 0 and all(x["passed"] for x in result["suites"].values()),
                 "Required pilot aggregation failed")
            result["passed"] = True
            result["status"] = "Declared single-grid u3/W2 execution and partial diagnostics passed; refinement and mixed H6 remain pending"
            result["limitations"] = [
                "Only one second-response radial grid; no second-response convergence claim.",
                "Intermediate-radius first-field and second-field FD/interpolation errors remain uncertified.",
                "Origin Taylor/conversion and inherited first-field origin errors are recorded; the partial exterior gates do not certify their propagated response errors.",
                "Direct provider bounds exclude induced interior h propagation; the separate full B/C transfer covers its continuum exterior-source contribution only.",
                "No integrated scalar/York flux, full H6 functional, finite-N scattering amplitude or physical large-N limit was evaluated.",
                "This reduction-first candidate remains distinct from the original coefficient-Galerkin model."]
            checkpoint()
            report(step=1, m={"third_all_declared_passed": 1, "third_required_failed": 0})
            print("FINAL "+json.dumps({"result": str(output), "checkpoints": str(events_path), "status": result["status"],
                  "source_commit": result["source_commit"], "counts": counts,
                  "wall_seconds": result["wall_seconds"], "peak_rss_bytes": result["peak_rss_bytes"]}), flush=True)
        except Exception as exc:
            result.update(passed=False, failed_phase=phase, status="failed: "+type(exc).__name__+": "+str(exc),
                          traceback=traceback.format_exc())
            checkpoint()
            report(m={"third_all_declared_passed": 0})
            print("FAILED "+json.dumps({"result": str(output), "checkpoints": str(events_path), "status": result["status"]}), flush=True)
            raise
        finally:
            signal.alarm(0)
            signal.signal(signal.SIGALRM, old_handler)
