"""Tests for the replay of voxel's dual-mirror fan crosswalk (boards #1948 and #1955; decision D29).

The replay pins the export byte for byte and checks its fan-level claims against the lane's own inputs. Each mutation
below changes one thing in a copy of the export, and the replay must then report a failure on the named check.
"""

from __future__ import annotations

import hashlib
import itertools

import pytest

import crosswalk_replay as cw
import strict_json as sj


def _objects():
    return sj.load(str(cw.EXPORT)), sj.load(str(cw.BRIDGE)), sj.load(str(cw.HANDOFF))


def _failed(results):
    return [name for name, passed, _ in results if not passed]


def _mutated(mutate):
    export, bridge, handoff = _objects()
    mutate(export)
    return _failed(cw.replay_objects(export, bridge, handoff))


def test_export_bytes_are_the_pinned_bytes():
    data = cw.EXPORT.read_bytes()
    assert hashlib.sha256(data).hexdigest() == cw.EXPORT_SHA256
    assert len(data) == 18502


def test_replay_passes_every_check_on_the_pinned_inputs():
    results = cw.replay()
    assert _failed(results) == []
    assert len(results) == 25


def test_main_reports_pass_and_returns_zero(capsys):
    assert cw.main() == 0
    assert "crosswalk replay: PASS | checks 25/25" in capsys.readouterr().out


def test_mutation_dropping_a_target_cone_breaks_the_count_and_the_pseudomanifold():
    failed = _mutated(lambda export: export["target_mirror_fan"]["maximal_cones_by_ray_coordinates_M"].pop())
    assert any("cone counts" in name for name in failed)
    assert any("target cones form a closed pseudomanifold" in name for name in failed)


def test_mutation_moving_a_shared_target_ray_breaks_the_shared_count():
    export, bridge, handoff = _objects()
    U = cw._ints(export["frame_map"]["matrix_U"])
    mapped = {
        frozenset(cw._vecmat(tuple(int(x) for x in ray), U) for ray in cone)
        for cone in export["source_mirror_fan"]["maximal_cones_by_ray_coordinates_M"]
    }
    target = export["target_mirror_fan"]
    cones = target["maximal_cones_by_ray_coordinates_M"]
    active = [tuple(int(x) for x in r) for r in target["active_rays_M"]]
    index = next(i for i, cone in enumerate(cones) if frozenset(cw._ints(cone)) in mapped)
    old = cw._ints(cones[index])
    existing = {frozenset(cw._ints(cone)) for cone in cones}
    new_cone = None
    for ray in active:
        if ray in old:
            continue
        candidate = (ray,) + old[1:]
        if frozenset(candidate) not in mapped and frozenset(candidate) not in existing:
            new_cone = candidate
            break
    assert new_cone is not None
    cones[index] = [list(r) for r in new_cone]
    failed = _failed(cw.replay_objects(export, bridge, handoff))
    assert any("13 shared maximal cones under U" in name for name in failed)


def test_mutation_changing_the_frame_map_breaks_the_pinned_U():
    failed = _mutated(lambda export: export["frame_map"]["matrix_U"][2].__setitem__(0, -2))
    assert any("frame map is the lane's pinned bridge U" in name for name in failed)


def test_mutation_flipping_a_circuit_weight_breaks_the_relation():
    failed = _mutated(lambda export: export["comparison_in_target_M_frame"]["primitive_affine_circuit_weights"].__setitem__(0, -1))
    assert any("circuit rays are the pinned five" in name for name in failed)
    assert any("affine relation" in name for name in failed)


def test_mutation_putting_the_facet_point_among_the_active_rays_is_caught():
    def mutate(export):
        active = export["target_mirror_fan"]["active_rays_M"]
        k = next(i for i, r in enumerate(active) if r == [1, 0, 0, 0])
        active[k] = [-1, 0, 0, 0]

    failed = _mutated(mutate)
    assert any("target active rays are the pinned eight" in name for name in failed)
    assert any("ninth boundary point" in name for name in failed)


def test_mutation_claiming_a_different_normalized_volume_is_caught():
    failed = _mutated(lambda export: export["target_mirror_fan"].__setitem__("normalized_volume", 35))
    assert any("normalized volume is 34" in name for name in failed)


def test_export_with_other_bytes_is_refused(tmp_path):
    tampered = tmp_path / "export.json"
    tampered.write_bytes(cw.EXPORT.read_bytes() + b" ")
    with pytest.raises(ValueError, match="is not the pinned"):
        cw.replay(export_path=tampered)


def test_drifted_copy_of_the_bridge_is_reported_by_its_digest(tmp_path):
    drifted = tmp_path / "bridge.json"
    drifted.write_bytes(cw.BRIDGE.read_bytes() + b" ")
    failed = [name for name, passed, _ in cw.replay(bridge_path=drifted) if not passed]
    assert failed == ["B6b's bridge digest equals the lane's bridge file"]


def _cross_polytope_boundary():
    """The 16 facets of the 4-dimensional cross-polytope: one sign per axis, on the vertices 0..7."""
    return [
        tuple(axis if sign > 0 else axis + 4 for axis, sign in enumerate(signs))
        for signs in itertools.product((1, -1), repeat=4)
    ]


def test_pseudomanifold_check_accepts_the_cross_polytope_boundary():
    facets = _cross_polytope_boundary()
    assert len(facets) == 16
    assert cw._pseudomanifold(facets)


def test_pseudomanifold_check_refuses_a_punctured_cross_polytope_boundary():
    assert not cw._pseudomanifold(_cross_polytope_boundary()[1:])
