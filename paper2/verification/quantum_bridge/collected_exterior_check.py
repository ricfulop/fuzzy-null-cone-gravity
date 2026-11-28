"""Tracked exact exterior collection and conditional bound-budget assessment.

Uses archived computed first-field coefficients. It never solves an inverse
or queries a production source point. A feasible remainder budget still
requires later integral evaluation and verified arithmetic error coverage.
"""

from datetime import datetime, timezone
from fractions import Fraction as F
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import signal
import sys
import time
import traceback

from run import report
from higher_local_geometry import local_geometry
from reduced_gaunt_exact import add, tensor_square
from reduced_gaunt_vertices import tensor_from_labels
from gaussian_radial_reference import GaussianRadialSource
from spherical_york_reference import WorkBudget
from spherical_origin_reference import SourceAlgebra
from collected_third_exterior import (FirstExteriorCatalog,
    build_third_expression_catalog, collect_third_exterior)
from collected_exterior_feasibility import assess_collected_feasibility
from collected_exterior_controls import run_collected_controls


ROOT = Path(__file__).resolve().parent
REFERENCE_SHA = "e9a9b7b9ea68fc2a9212c3f16245ee48c6604f5d9b53abbdac8f3e886e0940cd"
FAMILIES = ("F3", "r0", "r1", "r2")
SOURCE_FILES = (
    "collected_exterior_check.py", "collected_exterior_controls.py",
    "collected_third_exterior.py", "collected_exterior_feasibility.py",
    "collected_exterior_first_reference.json", "spherical_origin_reference.py",
    "gaussian_radial_reference.py", "spherical_york_reference.py",
    "spherical_green_reference.py", "solid_harmonic_reference.py",
    "kelvin_exterior_reference.py", "localized_exterior_reference.py",
    "higher_local_geometry.py", "reduced_gaunt_exact.py", "reduced_gaunt_vertices.py",
    "york_operator_fields.py", "run.py")


def _poly_record(poly):
    return [{"powers": list(p), "coefficient": str(c)} for p, c in sorted(poly.items())]


def _settings(config):
    fixed = {"calculation": "collected_exterior_feasibility", "radius": "4", "upper": "12",
             "absolute_tolerance": "1e-8", "relative_tolerance": "1e-8",
             "arithmetic_reserves": "1e-10", "prior_moment_enclosures": None,
             "panel_counts": [16, 32, 64, 128, 256, 512, 1024, 2048, 4096],
             "bounding_panels": 128, "rules": ["midpoint", "simpson"], "mills_orders": [0, 4, 8],
             "precision": 64, "reference_sha256": REFERENCE_SHA,
             "production_source_point_queries_required": 0, "production_inverse_solves_required": 0}
    for name, expected in fixed.items():
        if name not in config or config[name] != expected:
            raise ValueError("Declared feasibility protocol requires "+name+"="+str(expected))
    for name in ("wall_limit_seconds", "memory_limit_bytes", "max_checkpoint_bytes"):
        if type(config[name]) is not int or config[name] <= 0:
            raise ValueError("Finite positive execution limits required")
    if config["wall_limit_seconds"] > 1800 or config["memory_limit_bytes"] > 8589934592:
        raise ValueError("Feasibility exceeds the authorized wall/memory envelope")


def main(config):
    started = time.monotonic()
    output = ROOT/"output/collected_exterior_results.json"
    ledger_path = ROOT/"output/collected_exterior_checkpoints.jsonl"
    output.parent.mkdir(parents=True, exist_ok=True)
    result = {"run": os.environ.get("ORX_RUN_ID"), "source_commit": os.environ.get("ORX_COMMIT"),
              "configuration": config, "python": sys.version, "platform": platform.platform(),
              "status": "preparing", "assessment_complete": False, "all_moments_feasible": False,
              "checks": [], "full_provider_acceptance_established": False,
              "accuracy_certified": False, "independent_mixed_functional_validation": False,
              "four_point_evaluated": False,
              "scope": "Exact collected exterior surrogate and conditional nominal integration-budget feasibility"}
    counts = {"control_groups": 0, "required_completed": 0, "required_failed": 0,
              "moment_budgets_completed": 0}
    phase, memory_cap = "preparing", None
    ledger_bytes = event_count = 0
    ledger_hash = hashlib.sha256()
    budget = algebra = collection = None
    pg = {}
    old_handler = signal.getsignal(signal.SIGALRM)

    def checkpoint():
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        result.update(wall_seconds=time.monotonic()-started,
                      peak_rss_bytes=int(rss if sys.platform == "darwin" else 1024*rss), counts=dict(counts))
        result["checkpoint_ledger"] = {"path": ledger_path.name, "events": event_count,
            "bytes": ledger_bytes, "sha256": ledger_hash.hexdigest()}
        if budget is not None:
            result["shared_work"] = budget.snapshot()
        if algebra is not None:
            result["source_algebra_work"] = algebra.statistics()
        if collection is not None:
            result["collection_work"] = collection.statistics()
        result["PG_source_work"] = {name: source.statistics() for name, source in pg.items()}
        temporary = output.with_suffix(".tmp")
        temporary.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
        temporary.replace(output)

    with ledger_path.open("wb") as ledger:
        def progress(event):
            nonlocal ledger_bytes, event_count
            data = (json.dumps({"phase": phase, **event}, separators=(",", ":"), allow_nan=False)+"\n").encode()
            if ledger_bytes+len(data) > config["max_checkpoint_bytes"]:
                raise RuntimeError("Declared feasibility checkpoint-byte cap exceeded")
            ledger.write(data)
            ledger.flush()
            ledger_hash.update(data)
            ledger_bytes += len(data)
            event_count += 1
            stage = event.get("stage")
            row = event.get("control_result", event.get("row"))
            if row is not None and "passed" in row:
                counts["required_completed"] += 1
                counts["required_failed"] += int(not row["passed"])
            if stage == "collected_control_completed":
                counts["control_groups"] += 1
                report(step=counts["control_groups"])
            if phase == "collected_exterior" and stage == "collected_exterior_compiled":
                result["collected_sources"] = json.loads(data)["collection_result"]
            if phase == "enclosure_feasibility" and stage == "collected_feasibility_moment_completed":
                counts["moment_budgets_completed"] += 1
                report(step=counts["moment_budgets_completed"])
            print("COLLECTED PROGRESS "+data.decode().rstrip(), flush=True)
            report(m={"collected_required_completed": counts["required_completed"],
                      "collected_required_failed": counts["required_failed"],
                      "collected_moment_budgets_completed": counts["moment_budgets_completed"]})
            rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            rss = int(rss if sys.platform == "darwin" else 1024*rss)
            if memory_cap is not None and rss > memory_cap:
                raise MemoryError("Declared sampled feasibility memory limit exceeded")

        def check(name, passed, **details):
            row = {"name": name, "passed": bool(passed), **details}
            result["checks"].append(row)
            progress({"stage": "collected_driver_check", "row": row})
            checkpoint()
            if not passed:
                raise AssertionError(name+"; completed evidence retained")

        def timeout(signum, frame):
            raise TimeoutError("Declared feasibility wall-clock limit reached")

        def zero_evaluation_check(label):
            shared = budget.snapshot()
            compiled = collection.statistics()
            forbidden = {"shared_"+key: shared["counts"][key] for key in
                         ("fd_unknowns", "point_evaluations", "cartesian_calls", "projection_products")}
            forbidden["shared_provider_calls"] = shared["provider_calls"]
            forbidden.update({"collection_"+key: compiled["work"][key] for key in
                              ("point_evaluations", "interval_operations", "u0_queries")})
            forbidden.update({"collection_"+key: compiled[key] for key in
                              ("cached_radii", "field_evaluations", "inverse_solves", "central_moment_quadratures")})
            for name, source in pg.items():
                numerical = source.statistics()["numerical_work"]
                forbidden.update({"PG_"+name+"_"+key: numerical[key] for key in
                                  ("point_evaluations", "moment_steps", "cached_radii")})
            check(label, all(value == 0 for value in forbidden.values()), actual=forbidden)

        try:
            _settings(config)
            memory_cap = config["memory_limit_bytes"]
            deadline = datetime.fromisoformat(config["authorization_deadline_utc"].replace("Z", "+00:00"))
            wall = min(int(config["wall_limit_seconds"]-(time.monotonic()-started)),
                       int((deadline-datetime.now(timezone.utc)).total_seconds()))
            if wall <= 0:
                raise ValueError("No positive authorized execution window remains")
            signal.signal(signal.SIGALRM, timeout)
            signal.alarm(wall)
            result["effective_alarm_seconds"] = wall
            raw = (ROOT/"collected_exterior_first_reference.json").read_bytes()
            if len(raw) > 5_000_000 or hashlib.sha256(raw).hexdigest() != REFERENCE_SHA:
                raise ValueError("Pinned data-only exterior fixture changed")
            fixture = json.loads(raw)
            result["reference_provenance"] = {key: fixture[key] for key in
                ("source_run", "source_commit", "source_result_sha256", "original_first_reference_sha256")}
            result["source_hashes"] = {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCE_FILES}
            checkpoint()
            print("CONFIGURATION "+json.dumps(result, allow_nan=False), flush=True)
            report(m={"collected_assessment_complete": 0, "collected_all_moments_feasible": 0,
                      "collected_required_completed": 0, "collected_required_failed": 0,
                      "collected_moment_budgets_completed": 0})

            phase = "inline_controls"
            report(phase=phase, step=0, of=8, unit="groups")
            result["controls"] = run_collected_controls(config, progress)
            check("inline_control_completeness", result["controls"]["passed"] and counts["control_groups"] == 8,
                  expected_groups=8, actual_groups=counts["control_groups"])

            phase = "coefficient_catalog"
            report(phase=phase, step=0, of=1, unit="catalogues")
            catalog = FirstExteriorCatalog.from_diagnostics(fixture["first_fields"], provenance=result["reference_provenance"])
            budget = WorkBudget(**config["shared_work_caps"])
            algebra = SourceAlgebra(budget, **config["source_algebra_caps"])
            anchors = {}
            for block in fixture["first_coefficient_anchors"]:
                for row in block.get("full_matched_Laurent_comparisons", ()):
                    key = (*row["primitive"], row["tail_power"], 0)
                    if key in anchors:
                        raise ValueError("Duplicate stored coefficient anchor")
                    anchors[key] = {"computed_coefficient": F(row["computed_coefficient"]),
                                    "absolute_error_bound": F(row["coefficient_error_bound"]),
                                    "provenance": {"stored_comparison": row, **result["reference_provenance"]}}
            result["catalog_provenance"] = {"radius_exact": fixture["radius_exact"],
                "coefficient_anchor_count": len(anchors), "physical_coefficients_replaced": False,
                "inverse_fields_reconstructed": False}
            check("catalog_anchor", catalog.radius_exact == F(config["radius"]))
            report(step=1)

            phase = "exact_geometry"
            report(phase=phase, step=0, of=1, unit="directions")
            zero = [[F(0)]*3 for _ in range(3)]
            axis = [[-F(1, 2), F(0), F(0)], [F(0), -F(1, 2), F(0)], [F(0), F(0), F(1)]]
            xz = [[F(0), F(0), F(1)], [F(0), F(0), F(0)], [F(1), F(0), F(0)]]
            q, s = tensor_from_labels(axis, zero), tensor_from_labels(zero, xz)
            geometry = local_geometry(q, s, local_R_order=4, density_order=6, york_order=3, progress=progress)
            s2, r2 = tensor_square(s), geometry["R"][2]
            polynomials = {"u": add(s2, r2, -1), "v": add(r2, s2, 7),
                           **{"b1_"+str(i): p for i, p in enumerate(geometry["b"][1])}}
            records = {name: _poly_record(poly) for name, poly in polynomials.items()}
            check("complete_raw_PG_source_identity", records == fixture["first_pg_polynomials"],
                  source_polynomials=records, expected_direction=fixture["direction"])
            for name, source_name in (("u", "u"), ("V0", "b1_0"), ("V1", "b1_1"), ("V2", "b1_2")):
                pg[name] = GaussianRadialSource(polynomials[source_name], F(1),
                    ell_max=4 if name == "u" else 5, **config["pg_source_caps"])
            profiles = {name: {"beta": F(1), "profiles": source.profile.profiles,
                              "provenance": {"raw_source": name, **result["reference_provenance"]}}
                        for name, source in pg.items()}
            report(step=1)
            checkpoint()

            phase = "exact_source_closure"
            report(phase=phase, step=0, of=1, unit="closures")
            expressions = build_third_expression_catalog(algebra, {"q": q, "s": s, "geometry": geometry}, catalog)
            source_expressions = {"F3": expressions["F3"], **{"r"+str(i): e for i, e in enumerate(expressions["r"])}}
            support = {}
            for name, expression in source_expressions.items():
                expected = fixture["recorded_third_support"]["families"][name]
                modes = [list(mode) for mode in expression.modes]
                support[name] = {"mode_keys": modes, "expression_terms": len(expression.terms)}
                check("source_closure_reproduction_"+name,
                      modes == expected["actual_expression_modes"] and len(expression.terms) == expected["expression_terms"],
                      actual=support[name], expected_modes=expected["actual_expression_modes"],
                      expected_terms=expected["expression_terms"])
            result["source_support"] = support
            report(step=1)

            phase = "collected_exterior"
            report(phase=phase, step=0, of=1, unit="collections")
            collection = collect_third_exterior(expressions=expressions, catalog=catalog,
                first_pg_profiles=profiles, coefficient_error_anchors=anchors, budget=budget,
                caps=config["collection_caps"], u0_enclosure=None, progress=progress)
            check("complete_production_families", set(collection.family_names) == set(FAMILIES),
                  actual=list(collection.family_names), expected=list(FAMILIES))
            total_modes = 0
            for name in FAMILIES:
                actual = [list(mode) for mode in collection.family(name).mode_keys]
                expected = fixture["recorded_third_support"]["families"][name]["retained_modes"]
                check("collected_mode_retention_"+name, actual == expected, actual=actual, expected=expected)
                total_modes += len(actual)
            zero_evaluation_check("zero_evaluation_before_bounds")
            report(step=1)
            checkpoint()

            phase = "enclosure_feasibility"
            report(phase=phase, step=0, of=4*total_modes, unit="moments")
            options = {key: config[key] for key in ("radius", "upper", "absolute_tolerance",
                "relative_tolerance", "arithmetic_reserves", "prior_moment_enclosures", "panel_counts",
                "bounding_panels", "rules", "mills_orders", "precision")}
            assessment = assess_collected_feasibility(collection, **options,
                                                       caps=config["feasibility_caps"], progress=progress)
            result["feasibility"] = assessment
            check("assessment_complete_coverage", assessment["complete_coverage"] and
                  counts["moment_budgets_completed"] == 4*total_modes,
                  expected_moments=4*total_modes, actual_moments=counts["moment_budgets_completed"])
            zero_evaluation_check("zero_evaluation_after_bounds")
            result["assessment_complete"] = counts["required_failed"] == 0
            result["all_moments_feasible"] = assessment["status"] == "feasible"
            result["status"] = ("Complete conditional bound-budget assessment; a declared schedule fits" if
                result["all_moments_feasible"] else "Complete bound-budget assessment; no declared schedule proved sufficient")
            phase = "export"
            report(phase=phase, step=0, of=1, unit="reports")
            checkpoint()
            report(step=1, m={"collected_assessment_complete": int(result["assessment_complete"]),
                "collected_all_moments_feasible": int(result["all_moments_feasible"]),
                "collected_required_completed": counts["required_completed"],
                "collected_required_failed": counts["required_failed"]})
            print("FINAL "+json.dumps({"result": str(output), "checkpoints": str(ledger_path),
                "status": result["status"], "counts": counts, "source_commit": result["source_commit"],
                "wall_seconds": result["wall_seconds"], "peak_rss_bytes": result["peak_rss_bytes"]}), flush=True)
        except Exception as exc:
            result.update(status="failed: "+type(exc).__name__+": "+str(exc),
                          failed_phase=phase, traceback=traceback.format_exc(),
                          assessment_complete=False, all_moments_feasible=False)
            checkpoint()
            report(m={"collected_assessment_complete": 0, "collected_all_moments_feasible": 0,
                      "collected_required_completed": counts["required_completed"],
                      "collected_required_failed": counts["required_failed"],
                      "collected_moment_budgets_completed": counts["moment_budgets_completed"]})
            print("FAILED "+json.dumps({"result": str(output), "checkpoints": str(ledger_path),
                                       "status": result["status"], "counts": counts}), flush=True)
            raise
        finally:
            signal.alarm(0)
            signal.signal(signal.SIGALRM, old_handler)
