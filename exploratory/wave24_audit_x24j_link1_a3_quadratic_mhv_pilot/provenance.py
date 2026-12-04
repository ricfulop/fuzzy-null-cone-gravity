"""Record independently verified upstream Git inputs and freeze boundaries."""

from audit_io import BASE, COMMIT_E, GATE, SOURCE_E, TRACK, TRACK_PATH, at, digest, git_show, write



def touched(commit):
    # Git's show --name-only is used to enumerate each commit delta.
    import subprocess
    from audit_io import HERE
    out = subprocess.check_output(["git", "show", "--format=", "--name-only", commit], cwd=HERE).decode()
    return set(out.splitlines()) - {""}


def checks():
    gate = at(GATE, f"{TRACK_PATH}/design_gate.json")
    gate_pins = {}
    for name, expected in gate["gate_file_sha256"].items():
        gate_pins[name] = digest(git_show(f"{GATE}:{TRACK_PATH}/{name}")) == expected == digest(
            git_show(f"{TRACK}:{TRACK_PATH}/{name}"))
    pin_paths = [(COMMIT_E, f"{SOURCE_E}/certificates/{f}.json")
                 for f in ("one_loop_ab", "inner_box", "support", "bounding_boxes")]
    pin_paths += [(TRACK, f"{TRACK_PATH}/{f}") for f in (
        "h10/enclosure.json", "pilot/g3_replay.json", "pilot/g4.json", "pilot/transcription.json",
        "c5/replay_v21.json", "results.json", "results/cpu_ledger.json")]
    manifest = {f"{sha}:{name}": digest(git_show(f"{sha}:{name}")) for sha, name in pin_paths}
    gate_files = touched(GATE)
    release_files = touched(TRACK)
    combined = gate_files | release_files
    no_new_results = all(path.removeprefix(TRACK_PATH + "/").startswith("inputs/") or
                         path.rsplit("/", 1)[-1] in
                         {"design_gate.json", "decisions.tsv", "common24j.py", "design_gate_build.py",
                          "fetch_inputs.py", "verdict.py"} for path in gate_files)
    result = at(TRACK, f"{TRACK_PATH}/results.json")
    report = git_show(f"{TRACK}:{TRACK_PATH}/decisions.tsv").decode()
    archived_cpu = at(TRACK, f"{TRACK_PATH}/results/cpu_ledger.json")
    replay = at(TRACK, f"{TRACK_PATH}/pilot/g3_replay.json")
    return {
        "base": BASE, "gate": GATE, "release": TRACK, "gate_pins": gate_pins,
        "design_identical": git_show(f"{GATE}:{TRACK_PATH}/design_gate.json") == git_show(
            f"{TRACK}:{TRACK_PATH}/design_gate.json"),
        "gate_files": len(gate_files), "new_production_results_at_gate": not no_new_results,
        "all_in_scope": all(path.startswith(TRACK_PATH + "/") for path in combined),
        "release_total_files": len(combined), "first_result_delta_files": len(release_files),
        "archived_leaf_counts": {k: v["sub_boxes_replayed"] for k, v in replay["boxes"].items()},
        "archived_widths_equal": replay["widths_24h"]["equal"],
        "archived_n8_targets": replay["n8_control"]["corner_targets_checked"],
        "applicability": {k: v for k, v in result["controls"].items() if k.endswith("certified_bound")},
        "d14_log": next(line for line in report.splitlines() if line.startswith("D14\t")),
        "archived_cpu": {"total_s": archived_cpu["total_cpu_s"], "max_job_s": max(e["cpu_s"] for e in archived_cpu["entries"]),
                         "max_start_load_abc": max(e["load_1min_at_start"] for e in archived_cpu["entries"]
                                                   if e["part"] in {"A", "B", "C"})},
        "input_sha256": manifest,
        "unrecognized_file_extensions": sorted({path.rsplit(".", 1)[-1] for path in combined}
                                                 - {"json", "log", "lean", "md", "pdf", "png", "py", "sh", "tsv", "txt"}),
    }


if __name__ == "__main__":
    write("provenance.json", checks())
