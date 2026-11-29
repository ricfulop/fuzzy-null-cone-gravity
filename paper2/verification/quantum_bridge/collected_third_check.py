"""Actual collected-Simpson corrections in the original u3/W2 pilot.

The existing driver owns the source recursion, field solves and diagnostics.
This wrapper selects an explicit exterior factory, inline controls and final
inspection of retained moment records. It performs no replacement field solve.
"""

from fractions import Fraction as F
import json
from pathlib import Path

from run import report
from third_response_check import main as third_main
from collected_third_adapter import make_collected_third_factory
from collected_exterior_controls import run_collected_controls
from collected_simpson_controls import CONTROL_GROUPS, run_simpson_controls


FAMILIES = ("F3", "r0", "r1", "r2")
MOMENTS = ("B", "C", "T", "T1")
REPLAY_FIXTURE = "collected_moment_replay_fixture.json"
REPLAY_SHA256 = "3102db90a054d1f9bc1fa31d4ffc5cd552e46811256ba4552774c992d9b71176"
SOURCE_FILES = (
    "collected_third_check.py", "collected_third_adapter.py",
    "collected_simpson_reference.py", "collected_simpson_controls.py",
    "collected_third_exterior.py", "collected_exterior_feasibility.py",
    "collected_exterior_controls.py", "collected_third_config.json")


def _settings(config):
    if config.get("calculation") != "collected_third_response_pilot":
        raise ValueError("Unexpected collected third-response selector")
    if config["wall_limit_seconds"] > 1800 or config["memory_limit_bytes"] > 8589934592:
        raise ValueError("Collected pilot exceeds the declared wall/memory envelope")
    fixed = {"allowed_moment_radii": ["4", "5"], "upper": "12", "panels": 8192,
             "absolute_tolerance": "1e-8", "relative_tolerance": "1e-8",
             "arithmetic_reserves": "1e-10", "bounding_panels": 128,
             "mills_orders": [0, 4, 8], "precision": 64}
    for name, expected in fixed.items():
        if config["collected_simpson"].get(name) != expected:
            raise ValueError("Declared collected pilot requires "+name+"="+str(expected))
    if config.get("collected_identity_radii") != ["4", "5"] or config.get("collected_identity_tolerance") != 1e-10:
        raise ValueError("The two explicit continuation identity gates are fixed")
    if "collected_moment_replay" in config:
        expected = {"fixture": REPLAY_FIXTURE, "sha256": REPLAY_SHA256,
                    "max_bytes": 33554432}
        if config["collected_moment_replay"] != expected:
            raise ValueError("Only the pinned five-query c8 replay bundle is declared")
        if config["source_intervals"] != 256:
            raise ValueError("Accepted-query continuation retains the N256 response grid")


def _inspect_completed(state):
    """Read already completed records; never request a moment or source value."""
    providers = state.get("providers", {})
    if set(providers) != set(FAMILIES) or not callable(state.get("work_statistics")):
        return [{"name": "collected_final_provider_families", "passed": False,
                 "expected": list(FAMILIES), "actual": sorted(providers)}]
    family_names = {name: getattr(providers[name], "family_name", None) for name in FAMILIES}
    family_identity = {"name": "collected_final_provider_family_identity",
                       "passed": all(family_names[name] == name for name in FAMILIES),
                       "actual": family_names}
    if not family_identity["passed"]:
        return [family_identity]
    before = json.loads(json.dumps(state["work_statistics"](), allow_nan=False))
    expected, actual, duplicates, rejected = set(), set(), [], []
    query_expected = {(name, radius) for name in FAMILIES for radius in ("4", "5")}
    query_actual, query_duplicates = set(), []
    records = {}
    for name in FAMILIES:
        provider = providers[name]
        modes = tuple(provider.mode_keys)
        for ell, m in modes:
            expected.update((name, ell, m, radius, moment)
                            for radius in ("4", "5") for moment in MOMENTS)
        record = provider.completed_moment_records()
        records[name] = record
        for query in record["cached_queries"]:
            radius = query["radius_exact"]
            query_key = (name, radius)
            if query_key in query_actual:
                query_duplicates.append(query_key)
            query_actual.add(query_key)
            for mode in query["modes"]:
                ell, m = mode["mode"]
                for moment, evidence in mode["moments"].items():
                    key = (name, ell, m, radius, moment)
                    if key in actual:
                        duplicates.append(key)
                    actual.add(key)
                    if any(evidence.get(flag) is not True for flag in
                           ("accepted", "full_moment_tolerance_met", "arithmetic_reserve_verified")):
                        rejected.append(key)
    after = json.loads(json.dumps(state["work_statistics"](), allow_nan=False))
    rows = [
        family_identity,
        {"name": "collected_final_inspection_does_not_evaluate", "passed": before == after,
         "before_work": before, "after_work": after},
        {"name": "collected_complete_parent_moment_coverage",
         "passed": (actual == expected and not duplicates and not rejected and
                    query_actual == query_expected and not query_duplicates and len(expected) == 2648),
         "expected_records": len(expected), "actual_records": len(actual),
         "missing": sorted(expected-actual), "unexpected": sorted(actual-expected),
         "duplicates": duplicates, "rejected": rejected,
         "expected_queries": sorted(query_expected), "actual_queries": sorted(query_actual),
         "duplicate_queries": query_duplicates, "completed_provider_records": records,
         "scope": "Accepted nominal parent moments only; propagated response gates remain separate"}]
    if state.get("replay_enabled"):
        work = {name: providers[name].statistics() for name in FAMILIES}
        imported = {name: work[name].get("imported_queries") for name in FAMILIES}
        new = {name: work[name].get("new_accepted_queries") for name in FAMILIES}
        imported_rows = {name: work[name].get("imported_moment_records") for name in FAMILIES}
        rows.append({"name": "collected_imported_and_new_query_coverage",
            "passed": (imported == {"F3": 2, "r0": 1, "r1": 1, "r2": 1} and
                       new == {"F3": 0, "r0": 1, "r1": 1, "r2": 1} and
                       imported_rows == {"F3": 504, "r0": 368, "r1": 368, "r2": 336}),
            "imported_queries": imported, "new_accepted_queries": new,
            "imported_moment_records": imported_rows,
            "expected_new_moment_records": 1072,
            "historical_work_counted_as_new": False})
        final_work = json.loads(json.dumps(state["work_statistics"](), allow_nan=False))
        rows[1]["passed"] = before == after == final_work
        rows[1]["after_work"] = final_work
    return rows


def main(config):
    _settings(config)
    replay_enabled = "collected_moment_replay" in config
    report(m={"collected_accepted_parent_queries": 0,
              "collected_imported_parent_queries": 0,
              "collected_new_parent_queries": 0,
              "collected_new_quadrature_nodes": 0})
    options = dict(config["collected_simpson"])
    options["allowed_moment_radii"] = tuple(F(r) for r in options["allowed_moment_radii"])
    options["upper"] = F(options["upper"])
    state = {"replay_enabled": replay_enabled}
    completed_queries, imported_queries, new_queries = set(), set(), set()
    new_query_nodes = {}
    holder = {}

    def make_factory():
        replay_options = {}
        if replay_enabled:
            if "replay" not in holder:
                raise RuntimeError("Pinned replay controls must complete before source attachment")
            replay_options = {"replay": holder["replay"], "scientific_config": config}
        return make_collected_third_factory(
            collection_caps=config["collected_collection_caps"], simpson_options=options,
            identity_radii=tuple(F(r) for r in config["collected_identity_radii"]),
            identity_tolerance=config["collected_identity_tolerance"],
            provenance={"calculation": config["calculation"],
                        "method": "Actual enclosed Simpson integration of computed collected third sources"},
            **replay_options)

    def replay_controls(control_config, progress=None):
        # Loading, metadata validation and controls occur inside the driver's
        # alarm and checkpoint scope, before any production source is built.
        from collected_moment_replay import AcceptedMomentReplay, run_replay_controls
        settings = control_config["collected_moment_replay"]
        with (Path(__file__).parent/settings["fixture"]).open("rb") as stream:
            data = stream.read(settings["max_bytes"]+1)
        replay = AcceptedMomentReplay.from_json_bytes(data,
            expected_sha256=settings["sha256"], max_bytes=settings["max_bytes"], progress=progress)
        result = run_replay_controls(replay, control_config, progress=progress)
        if result.get("passed") is not True:
            raise AssertionError("Accepted-query replay controls did not pass")
        holder["replay"] = replay
        return result

    def attach(**context):
        if "factory" in holder:
            raise RuntimeError("The source factory may be attached only once")
        factory = make_factory()
        holder["factory"] = factory
        attached = factory(**context)
        state.update(attached)
        return attached

    def observe(event, phase):
        if phase not in ("third_source_assembly", "third_responses", "response_error_diagnostics"):
            return
        if event.get("stage") == "collected_third_provider":
            event = event["provider_event"]
        stage = event.get("stage")
        if stage == "collected_simpson_progress":
            record = event["progress_result"]
            new_query_nodes[(record["family"], record["radius_exact"])] = record["nodes_completed"]
            report(m={"collected_new_quadrature_nodes": sum(new_query_nodes.values())})
        if stage in ("collected_simpson_moment_completed", "collected_moment_replay_query_imported"):
            imported = stage == "collected_moment_replay_query_imported"
            record = event["import_result" if imported else "moment_result"]
            if record.get("accepted") is True and record.get("arithmetic_reserve_verified") is True:
                key = (record["family"], record["radius_exact"])
                completed_queries.add(key)
                (imported_queries if imported else new_queries).add(key)
            report(m={"collected_accepted_parent_queries": len(completed_queries),
                      "collected_imported_parent_queries": len(imported_queries),
                      "collected_new_parent_queries": len(new_queries)})

    controls = [
        ("collected_controls", 8, run_collected_controls, "collected_control_completed"),
        ("simpson_controls", len(CONTROL_GROUPS), run_simpson_controls,
         "collected_simpson_control_completed")]
    source_files = SOURCE_FILES
    if replay_enabled:
        controls.append(("replay_controls", 3, replay_controls, "collected_moment_replay_control_completed"))
        source_files += ("collected_moment_replay.py", REPLAY_FIXTURE)

    third_main(config, expected_calculation="collected_third_response_pilot",
        exterior_factory=attach,
        additional_controls=tuple(controls),
        additional_source_files=source_files, progress_observer=observe,
        additional_final_checks=(lambda: _inspect_completed(state),))
