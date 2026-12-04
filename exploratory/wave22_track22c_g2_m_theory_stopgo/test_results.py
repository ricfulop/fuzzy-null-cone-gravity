import copy
import json
import os
import re
import subprocess

import pytest

from reproduce import HERE, SEVERITIES, build_handoff, exact_checks, json_text, read_tsv
from screen import verdict


def strict_json(path):
    def reject_constant(value):
        raise ValueError(value)

    def unique_object(pairs):
        result = dict(pairs)
        if len(result) != len(pairs):
            raise ValueError("duplicate object key")
        return result

    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=reject_constant,
        object_pairs_hook=unique_object,
    )


def check_handoff(value):
    assert json_text(value) == json_text(build_handoff())


def fields(value, prefix=()):
    if isinstance(value, dict):
        for key, child in value.items():
            path = (*prefix, key)
            yield path
            yield from fields(child, path)
    elif isinstance(value, list):
        for index, child in enumerate(value):
            path = (*prefix, index)
            yield path
            yield from fields(child, path)


def test_handoff_reproduces_byte_for_byte():
    path = HERE / "wave23_handoff.json"
    check_handoff(strict_json(path))
    assert path.read_text(encoding="utf-8") == json_text(build_handoff())


@pytest.mark.parametrize("path", list(fields(build_handoff())), ids=lambda path: ".".join(map(str, path)))
def test_each_serialized_handoff_field_rejects_mutation(path):
    mutated = copy.deepcopy(strict_json(HERE / "wave23_handoff.json"))
    container = mutated
    for key in path[:-1]:
        container = container[key]
    assert container[path[-1]] is not None
    container[path[-1]] = None
    with pytest.raises(AssertionError):
        check_handoff(mutated)


def test_headline_numbers_against_sources():
    handoff = strict_json(HERE / "wave23_handoff.json")
    assert handoff["cases_screened"] == 16
    assert handoff["arxiv_ids_verified_by_alphaxiv"] == 34
    assert handoff["institutional_originals"] == 2
    assert handoff["criterion_pass_counts"] == dict.fromkeys("abcd", 0)
    assert handoff["verdict"] == "STOP"
    assert tuple(handoff["severity"].values()) == (1, 3, 1, 3, 2)
    checks = exact_checks()
    assert (checks["joyce_a1_tori"], checks["joyce_resolved_b2"], checks["joyce_resolved_b3"]) == (12, 12, 43)
    assert (checks["barbuta_neck_a4_points"], checks["barbuta_transverse_ade_rank"],
            checks["barbuta_weight_10_jump_codimension"]) == (2, 4, 6)
    assert checks["local_su5_displayed_multiplicities"] == [3, 4, 2]
    assert checks["local_su5_displayed_antifundamental_index"] == 2
    assert checks["local_su5_displayed_cubic_anomaly"] == 1
    assert checks["residual_z2_d5_charge_from_z6"] == 0


@pytest.mark.parametrize("clause", ["a", "b", "c"])
def test_reachability_responds_to_a_changed_input(clause):
    gate = strict_json(HERE / "criteria.json")["reachability_erratum_33"]["synthetic_input"]
    gate[clause] = False
    assert verdict([gate], search_closed=True) == ("STOP" if clause == "a" else "OPEN")


def test_tables_have_unique_ids_and_traceable_evidence():
    specs = [
        ("literature.tsv", "id"), ("findings.tsv", "id"),
        ("decisions.tsv", "id"), ("candidates.tsv", "case"),
    ]
    for name, key in specs:
        rows = read_tsv(name)
        assert len(rows) == len({row[key] for row in rows})
        assert len(rows) == len({tuple(row.values()) for row in rows})
        assert all(None not in row and all(row.values()) for row in rows)
    sources = {row["id"]: row for row in read_tsv("literature.tsv")}
    for id_, row in sources.items():
        if "alphaXiv" in row["verification_route"]:
            assert re.fullmatch(re.escape(id_) + r"v\d+", row["version"])
            assert row["url"].endswith("/" + id_)
    for row in read_tsv("candidates.tsv"):
        assert set(row["sources"].split(";")) <= sources.keys()
        assert all(row[key] in {"0", "1"} for key in "abcd")


def test_report_verdicts_severities_and_limits():
    report = (HERE / "report.md").read_text(encoding="utf-8")
    for task in range(4):
        assert f"| {task} ·" in report
    for finding in read_tsv("findings.tsv"):
        assert finding["severity"] in SEVERITIES
        assert finding["id"] in report and finding["severity"] in report
    assert report.rsplit("\n## ", 1)[-1].startswith("Honest Open Limits\n")
    assert "certified" in report and "numerical simulation" in report


def test_text_hygiene_and_required_environment():
    banned = bytes((111, 114, 120))
    controls = set(range(32)) - {9, 10} | {127}
    suffixes = {".md", ".json", ".tsv", ".py", ".lean", ".txt"}
    for file in HERE.iterdir():
        if file.is_file():
            assert file.suffix in suffixes, file
            data = file.read_bytes()
            data.decode("utf-8")
            assert banned not in data.lower(), file
            assert not set(data).intersection(controls), file
            if file.suffix == ".json":
                strict_json(file)
    assert {
        key: os.environ.get(key)
        for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "TORCH_NUM_THREADS", "ELAN_OFFLINE", "PYTHONDONTWRITEBYTECODE")
    } == {
        "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
        "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1",
    }


def test_git_scope_and_frozen_bytes():
    if not (HERE.parent.parent / ".git").exists():
        return  # Artifact mirror contains no checkout metadata.

    def git(*args):
        return subprocess.check_output(["git", *args], cwd=HERE, text=True).strip()

    handoff = build_handoff()
    base, freeze = handoff["base_sha"], handoff["freeze_sha"]
    prefix = f"exploratory/{HERE.name}/"
    assert git("rev-parse", f"{freeze}^") == base
    for name in ("criteria.json", "screen.py", "test_design.py"):
        committed = subprocess.check_output(["git", "show", f"{freeze}:{prefix}{name}"], cwd=HERE)
        assert committed == (HERE / name).read_bytes()
    assert all(path.startswith(prefix) for path in git("diff", "--name-only", base, "HEAD").splitlines())
    assert bytes((111, 114, 120)) not in git("log", "--format=%B", f"{base}..HEAD").lower().encode()
    for forbidden in ("c3c4dca", "a0a5f68", "417c8be"):
        assert subprocess.run(
            ["git", "merge-base", "--is-ancestor", forbidden, "HEAD"], cwd=HERE, check=False
        ).returncode == 1
