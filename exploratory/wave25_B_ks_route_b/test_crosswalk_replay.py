"""Tests for the replay of voxel's dual-mirror fan crosswalk (boards #1948, #1955, #1961, #1980, #2029, #2045, #2151, #2186, #2261, #2291, #2320, #2338, #2353, #2364, #2476, #2742, #2914, #3904, #3946 and #4013; decisions D29 to D45).

The replay pins the export byte for byte and checks its fan-level claims against the lane's own inputs. Each mutation
below changes one thing in a copy of the export, and the replay must then report a failure on the named check.
"""

from __future__ import annotations

import hashlib
import itertools
import math
from fractions import Fraction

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
    assert len(results) == 142


def test_main_reports_pass_and_returns_zero(capsys):
    assert cw.main() == 0
    assert "crosswalk replay: PASS | checks 142/142" in capsys.readouterr().out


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


def test_mutation_dropping_a_target_cone_through_the_wall_breaks_the_exceptional_strata():
    def mutate(export):
        cones = export["target_mirror_fan"]["maximal_cones_by_ray_coordinates_M"]
        doomed = frozenset(cw._ints(export["comparison_in_target_M_frame"]["target_only_cones"][0]))
        cones[:] = [cone for cone in cones if frozenset(cw._ints(cone)) != doomed]

    failed = _mutated(mutate)
    assert any("exceptional strata" in name for name in failed)


def test_mutation_dropping_a_dual_vertex_from_the_active_rays_changes_the_polytope():
    handoff = sj.load(str(cw.HANDOFF))
    cand = next(c for c in handoff["candidates"] if c["polytope_id"] == cw.TARGET)
    dropped = tuple(int(x) for x in cand["dual_vertices_M"][0])

    def mutate(export):
        active = export["target_mirror_fan"]["active_rays_M"]
        active[:] = [ray for ray in active if tuple(int(x) for x in ray) != dropped]

    failed = _mutated(mutate)
    assert any("pinned primal vertices" in name for name in failed)


def test_stratum_check_refuses_a_different_monomial(monkeypatch):
    monkeypatch.setattr(cw, "STRATUM_MONOMIAL", (1, -1, -1, 0))
    failed = _failed(cw.replay_objects(*_objects()))
    assert any("single anticanonical monomial" in name for name in failed)


def test_the_five_mirror_restriction_checks_pass_on_the_pinned_inputs_by_name():
    passed = {name: ok for name, ok, _ in cw.replay()}
    for name in (
        "exceptional strata: the walls are a triangle and an edge, complementary in the circuit, with 3 + 7 = 10 strata",
        "the anticanonical polytope of the target active rays has the pinned primal vertices as its vertices",
        "the anticanonical polytope has 100 lattice points, the origin among them",
        "each exceptional stratum has the single anticanonical monomial (1, -1, -1, -1)",
        "(1, -1, -1, -1) is -1 on each of the five circuit rays",
    ):
        assert passed[name] is True, name


def test_vertices_and_lattice_points_of_the_cube_are_its_corners_and_81_points():
    cube = [tuple(s if i == k else 0 for i in range(4)) for k in range(4) for s in (1, -1)]
    corners = {tuple(Fraction(s) for s in signs) for signs in itertools.product((-1, 1), repeat=4)}
    assert cw._vertices(cube) == corners
    assert len(cw._lattice_points(cube, [-1] * 4, [1] * 4)) == 81


def test_identity_and_a_mutated_diagonal_entry_are_refused_as_exchanges(monkeypatch):
    for candidate in (
        ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)),
        ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (-1, -1, 2, 1)),
    ):
        monkeypatch.setattr(cw, "EXCHANGE", candidate)
        failed = _failed(cw.replay_objects(*_objects()))
        assert any("is an involution with det -1" in name for name in failed), candidate


def test_another_involution_of_det_minus_one_is_refused_by_the_cone_check(monkeypatch):
    # With d = -1 the involution condition holds for any a, b, c, so (-2, -1, 2, -1) passes the involution check.
    # It moves the circuit ray (-1, -1, 2, -1), so only the cone check refuses it.
    monkeypatch.setattr(cw, "EXCHANGE", ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (-2, -1, 2, -1)))
    failed = _failed(cw.replay_objects(*_objects()))
    assert not any("is an involution" in name for name in failed)
    assert any("maps the 16 target cones" in name for name in failed)


def test_dropping_a_target_cone_breaks_the_exchange_invariance():
    failed = _mutated(lambda export: export["target_mirror_fan"]["maximal_cones_by_ray_coordinates_M"].pop(0))
    assert any("maps the 16 target cones" in name for name in failed)


def test_the_exchange_checks_pass_on_the_pinned_inputs_by_name():
    passed = {name: ok for name, ok, _ in cw.replay()}
    for name in (
        "the exchange T is an involution with det -1 (T^2 = I, det T = -1)",
        "the exchange maps the 16 target cones and the 15 mapped source cones (U T U^-1) onto themselves: 31 of 31",
        "the exchange permutes the 10 exceptional strata and fixes the stratum monomial (dual action T w)",
        "the exchange fixes 18 of the 100 monomials and swaps the other 82 in 41 pairs, so the even and odd coefficient spaces have dimensions 59 and 41",
    ):
        assert passed[name] is True, name


def test_identity_is_refused_by_the_monomial_count(monkeypatch):
    monkeypatch.setattr(cw, "EXCHANGE", cw.IDENTITY4)
    failed = _failed(cw.replay_objects(*_objects()))
    assert any("fixes 18 of the 100 monomials" in name for name in failed)


def test_the_odd_family_checks_pass_on_the_pinned_inputs_by_name():
    passed = {name: ok for name, ok, _ in cw.replay()}
    for name in (
        "the target wall {v0, v3} is a smooth cone: a 2 x 2 minor of its two rays is +-1",
        "the exchanged monomials have total normal degree at least 2 on each of the 7 target strata, so no odd section has a first-order term there",
        "on the target wall the exchanged monomials have smallest normal degree 2, with 4 at exponents (1, 1) and 2 at (2, 0)",
        "on the source strata the exchanged monomials have smallest normal degrees 1, 3 and 1",
        "the even surviving monomial (1, -1, -1, -1) has normal degree 0 on each exceptional stratum",
    ):
        assert passed[name] is True, name


def test_shifting_every_exchanged_degree_down_by_one_breaks_the_odd_family_checks(monkeypatch):
    original = cw._normal_degree
    T = cw._ints(cw.EXCHANGE)

    def shifted(w, rays):
        return original(w, rays) - (1 if cw._dual_action(T, w) != w else 0)

    monkeypatch.setattr(cw, "_normal_degree", shifted)
    failed = _failed(cw.replay_objects(*_objects()))
    assert any("at least 2 on each of the 7 target strata" in name for name in failed)
    assert any("on the target wall the exchanged monomials have smallest normal degree 2" in name for name in failed)
    assert any("on the source strata the exchanged monomials" in name for name in failed)
    assert not any("the even surviving monomial" in name for name in failed)


def test_identity_is_refused_by_the_odd_family_checks(monkeypatch):
    monkeypatch.setattr(cw, "EXCHANGE", cw.IDENTITY4)
    failed = _failed(cw.replay_objects(*_objects()))
    assert any("at least 2 on each of the 7 target strata" in name for name in failed)
    assert any("on the target wall the exchanged monomials" in name for name in failed)
    assert any("on the source strata the exchanged monomials" in name for name in failed)


def test_normal_degree_is_the_sum_of_one_plus_the_pairings():
    v0, _, _, v3, _ = cw.CIRCUIT_RAYS
    edge = (v0, v3)
    assert cw._normal_degree((1, -1, -1, -1), edge) == 0
    assert cw._normal_degree((0, 0, 0, 0), edge) == 2
    assert cw._normal_degree((1, -1, -1, -1), cw.CIRCUIT_RAYS) == 0
    assert cw._lowest_degree([], edge) is None


def test_unimodular_pair_accepts_the_target_wall_and_refuses_a_doubled_pair():
    v0, _, _, v3, _ = cw.CIRCUIT_RAYS
    assert cw._unimodular_pair(v0, v3)
    assert not cw._unimodular_pair((2, 0, 0, 0), (0, 2, 0, 0))


def test_the_global_component_and_chart_checks_pass_on_the_pinned_inputs_by_name():
    passed = {name: ok for name, ok, _ in cw.replay()}
    for name in (
        "the exchanged monomials have minimum toric vanishing order 1 on v0 = (-2, -1, 0, 0) and 0 on each of the other seven active rays",
        "each exchanged pair differs by (0, 0, 0, k) with k = w0 + w1 - 2 w2 + 2 w3 nonzero and k(Tw) = -k(w), so every odd basis section is divisible by t - 1 with t = chi(0, 0, 0, 1)",
        "12 of the 41 exchanged pairs have |k| = 1",
        "on the unimodular target cone {v0, v3, v1, v2} with chart coordinates (x, y, z, w) on (v0, v3, v1, v2), the exchanged monomials have minimum x-exponent 1, minimum y-exponent 0 and unequal z and w exponents, and T swaps z and w, so every odd basis section is divisible by x (z - w)",
        "the exchanged monomials of chart degree 3 are exactly the two pairs (1, 1, 1, 0) with (1, 1, 0, 1) and (2, 0, 1, 0) with (2, 0, 0, 1)",
    ):
        assert passed[name] is True, name


def test_identity_is_refused_by_the_global_component_and_chart_checks(monkeypatch):
    monkeypatch.setattr(cw, "EXCHANGE", cw.IDENTITY4)
    failed = _failed(cw.replay_objects(*_objects()))
    assert any("minimum toric vanishing order 1 on v0" in name for name in failed)
    assert any("12 of the 41 exchanged pairs" in name for name in failed)
    assert any("chart degree 3" in name for name in failed)
    assert any("unimodular target cone" in name for name in failed)


def test_a_chart_that_is_not_a_unimodular_target_cone_is_refused(monkeypatch):
    v0, v3, v1 = cw.CIRCUIT_RAYS[0], cw.CIRCUIT_RAYS[3], cw.CIRCUIT_RAYS[1]
    monkeypatch.setattr(cw, "CHART_RAYS", (v0, v3, v1, (0, 0, 0, 2)))
    failed = _failed(cw.replay_objects(*_objects()))
    assert any("unimodular target cone" in name for name in failed)


def test_pair_exponent_and_chart_exponents_at_the_pinned_examples():
    w = (-1, 2, 0, -1)
    assert cw._pair_k(w) == -1
    assert cw._pair_k(cw._dual_action(cw._ints(cw.EXCHANGE), w)) == 1
    assert cw._chart_exponents((1, -1, -1, -1), cw.CHART_RAYS) == (0, 0, 0, 0)
    assert cw._chart_exponents(w, cw.CHART_RAYS) == (1, 1, 1, 0)


def test_the_even_family_orbit_checks_pass_on_the_pinned_inputs_by_name():
    passed = {name: ok for name, ok, _ in cw.replay()}
    for name in (
        "the toric orbits are 77 on the source fan and 81 on the target fan, zero cone included, with nonzero cones of dimensions 1 to 4 numbering 8, 23, 30, 15 and 8, 24, 32, 16",
        "every toric orbit of both fans carries a surviving monomial, so the even family has no base point on any orbit",
        "71 of the 77 source orbits and 75 of the 81 target orbits carry a fixed surviving monomial, which restricts to that monomial",
        "the remaining 6 source and 6 target orbits have only exchanged surviving monomials, each with a partner that does not survive, so each even section w + Tw restricts to the single monomial w",
        "the singular orbits, those of nonsaturated cones, number 16 on the source fan (dimensions 2, 3, 4: 1, 4, 11) and 18 on the target fan (1, 5, 12)",
        "each singular orbit has exactly one surviving monomial, so its even section is a single monomial with a nonzero coefficient",
        "the surviving monomials on the singular orbits are five: three fixed, (1, -1, -1, -1), (-1, 3, 0, -1) and (-1, -1, 6, 7), and one exchanged pair, (-1, -1, 2, -1) with (-1, -1, 2, 7), so four independent even coefficients",
    ):
        assert passed[name] is True, name


def test_leaving_out_the_dense_torus_breaks_the_orbit_count(monkeypatch):
    original = cw._faces
    monkeypatch.setattr(cw, "_faces", lambda cones: {face for face in original(cones) if face})
    failed = _failed(cw.replay_objects(*_objects()))
    assert any("the toric orbits are 77 on the source fan" in name for name in failed)


def test_identity_is_refused_by_the_even_family_orbit_checks(monkeypatch):
    monkeypatch.setattr(cw, "EXCHANGE", cw.IDENTITY4)
    failed = _failed(cw.replay_objects(*_objects()))
    assert any("71 of the 77 source orbits" in name for name in failed)
    assert any("the remaining 6 source and 6 target orbits" in name for name in failed)
    assert any("the surviving monomials on the singular orbits are five" in name for name in failed)


def test_a_saturation_test_that_accepts_every_cone_breaks_the_singular_orbit_checks(monkeypatch):
    monkeypatch.setattr(cw, "_saturated", lambda cone: True)
    failed = _failed(cw.replay_objects(*_objects()))
    assert any("the singular orbits, those of nonsaturated cones" in name for name in failed)
    assert any("each singular orbit has exactly one surviving monomial" in name for name in failed)
    assert any("the surviving monomials on the singular orbits are five" in name for name in failed)


def test_saturation_separates_smooth_cones_from_nonsmooth_ones():
    e1, e2 = cw.IDENTITY4[0], cw.IDENTITY4[1]
    assert cw._saturated(cw.IDENTITY4)
    assert cw._saturated(())
    assert cw._saturated((e1, e2))
    assert not cw._saturated(((1, 0, 0, 0), (1, 2, 0, 0)))


def test_faces_of_a_simplicial_cone_are_its_sixteen_faces():
    faces = cw._faces([cw.IDENTITY4])
    assert len(faces) == 16
    assert frozenset() in faces


def test_the_active_rays_are_primitive_so_singular_orbits_are_the_nonsaturated_cones():
    export = sj.load(str(cw.EXPORT))
    for key in ("source_mirror_fan", "target_mirror_fan"):
        rays = cw._active(export[key])
        assert len(rays) == 8 and all(math.gcd(*r) == 1 for r in rays), key


def test_the_residual_and_six_monomial_checks_pass_on_the_pinned_inputs_by_name():
    passed = {name: ok for name, ok, _ in cw.replay()}
    for name in (
        "the 12 gap-one monomials with k = -1 give residual exponents w - p0 in the fixed lattice k = 0, for p0 = (-1, 0, -1, -1)",
        "the 12 residual exponents generate the saturated fixed lattice: their invariant factors are 1, 1, 1",
        "the gap-two pair (-1, -1, -1, -1) and (-1, -1, -1, 1) gives q = (0, -1, 0, 0), and q + Tq = (0, -2, 0, 1) lies in the fixed lattice",
        "the toric orbits of the two fans, zero cone counted once, number 84 in all",
        "the five-monomial section vanishes on 7 orbits; adding (-1, -1, -1, 0) leaves 5, two of dimension 3 and three of dimension 4",
        "each of the 5 orbits where the six-monomial section vanishes is smooth and carries a normal ray with exactly one first-order monomial, so the section is smooth along it",
        "of the 79 orbits with a surviving monomial of the six-monomial section, 75 have affinely independent supports, which excludes critical points on the orbit",
        "the four dependent supports each have one affine relation: the 2-cone's is (8, -7, -7, 6) on (-1, -1, -1, 0), (-1, -1, 2, -1), (-1, -1, 2, 7), (-1, -1, 6, 7), and the zero cone and the two rays carry the same relation with zero coefficients on the extra fixed monomials",
        "the circuit number 8^8 6^6 / 7^14 equals 782757789696 / 678223072849, which is not 1",
    ):
        assert passed[name] is True, name


def test_a_residual_base_with_k_plus_one_is_refused_by_the_kernel_check(monkeypatch):
    monkeypatch.setattr(cw, "RESIDUAL_BASE", (-1, 0, -1, 0))
    failed = _failed(cw.replay_objects(*_objects()))
    assert any("the 12 gap-one monomials with k = -1 give residual exponents" in name for name in failed)


def test_identity_is_refused_by_the_gap_two_membership(monkeypatch):
    monkeypatch.setattr(cw, "EXCHANGE", cw.IDENTITY4)
    failed = _failed(cw.replay_objects(*_objects()))
    assert any("the gap-two pair (-1, -1, -1, -1)" in name for name in failed)


def test_dropping_the_extra_fixed_monomial_breaks_the_zero_set_counts(monkeypatch):
    monkeypatch.setattr(cw, "SECTION_SIX", cw.SECTION_FIVE)
    failed = _failed(cw.replay_objects(*_objects()))
    assert any("the five-monomial section vanishes on 7 orbits" in name for name in failed)
    assert any("each of the 5 orbits where the six-monomial section vanishes" in name for name in failed)


def test_a_rank_test_that_accepts_every_support_breaks_the_independence_count(monkeypatch):
    monkeypatch.setattr(cw, "_affine_rank", lambda pts: len(pts))
    failed = _failed(cw.replay_objects(*_objects()))
    assert any("of the 79 orbits with a surviving monomial" in name for name in failed)
    assert any("the four dependent supports each have one affine relation" in name for name in failed)


def test_rank_and_minor_gcds_on_small_matrices():
    assert cw._rank([[1, 0], [0, 1]]) == 2
    assert cw._rank([[1, 2], [2, 4]]) == 1
    assert cw._rank([]) == 0
    assert cw._minors_gcd([(2, 0, 0, 0), (0, 3, 0, 0)], 1) == 1
    assert cw._minors_gcd([(2, 0, 0, 0), (0, 2, 0, 0)], 2) == 4
    assert cw._affine_rank([(0, 0, 0, 0), (1, 0, 0, 0)]) == 2


def test_six_monomial_export_bytes_are_the_pinned_bytes():
    data = cw.SIX_EXPORT.read_bytes()
    assert hashlib.sha256(data).hexdigest() == cw.SIX_EXPORT_SHA256
    assert len(data) == 42904


def test_six_monomial_export_with_other_bytes_is_refused(tmp_path):
    tampered = tmp_path / "six.json"
    tampered.write_bytes(cw.SIX_EXPORT.read_bytes() + b" ")
    with pytest.raises(ValueError, match="is not the pinned"):
        cw.replay(six_path=tampered)


def _six_objects():
    return sj.load(str(cw.EXPORT)), sj.load(str(cw.SIX_EXPORT))


def _six_mutated(mutate):
    export, six = _six_objects()
    mutate(six)
    return _failed(cw.replay_six_monomial(six, export))


def test_the_six_monomial_checks_pass_on_the_pinned_inputs_by_name():
    passed = {name: ok for name, ok, _ in cw.replay()}
    for name in (
        "the six-monomial export has the pinned schema and crosswalk digest, with 84 orbit entries",
        "the 84 exported cones are the lane's 84 toric orbits, each listed in the fans its phases name",
        "each exported saturation index is the gcd of the maximal minors of its cone, and 19 cones are singular",
        "each orbit carries the label its surviving monomials dictate, and the counts are 75, 3, 5 and 1",
        "the 2-cone's relation is the circuit (8, -7, -7, 6) of D36, and its circuit product is 8^8 6^6 / 7^14, not 1",
        "the discriminant's a, b and c are the monomials (-1, -1, -1, 0), the exchanged pair and (-1, -1, 6, 7), under the stated condition",
        "the critical specialization has a = 8, b = -7, c = 6 and unit coefficients elsewhere, and satisfies the condition",
        "the exported normalized log-Hessian has determinant -37632 (arithmetic on the exported matrix only)",
        "each of the 19 singular cones carries exactly one six-monomial survivor, so the unit section restricts to a nonvanishing monomial there",
    ):
        assert passed[name] is True, name


def test_primal_artifact_and_marks_bytes_are_the_pinned_bytes():
    primal = cw.PRIMAL.read_bytes()
    assert hashlib.sha256(primal).hexdigest() == cw.PRIMAL_SHA256
    assert len(primal) == 21848
    assert hashlib.sha256(cw.MARKS.read_bytes()).hexdigest() == cw.MARKS_SHA256


def test_primal_artifact_with_other_bytes_is_refused(tmp_path):
    tampered = tmp_path / "primal.json"
    tampered.write_bytes(cw.PRIMAL.read_bytes() + b" ")
    with pytest.raises(ValueError, match="is not the pinned"):
        cw.replay(primal_path=tampered)


def test_marks_with_other_bytes_are_refused(tmp_path):
    tampered = tmp_path / "marks.json"
    tampered.write_bytes(cw.MARKS.read_bytes() + b" ")
    with pytest.raises(ValueError, match="is not the pinned"):
        cw.replay(marks_path=tampered)


def _primal_objects():
    return sj.load(str(cw.PRIMAL)), sj.load(str(cw.MARKS))


def _primal_block(primal):
    return primal["ks_74_4_04_canonical_primal_lattice_and_T_action"]


def _primal_mutated(mutate):
    primal, marks = _primal_objects()
    mutate(primal, marks)
    return _failed(cw.replay_primal(primal, marks))


def _mark(marks, suffix):
    return next(m for m in marks["case1_marks"] if m["id"].endswith(suffix))


def test_the_primal_checks_pass_on_the_pinned_inputs_by_name():
    passed = {name: ok for name, ok, _ in cw.replay()}
    for name in (
        "the artifact has the pinned schema and cites the pinned Case I marks bytes",
        "the primal list has 100 distinct integer points, the origin first",
        "the list is the set of lattice points of the polytope cut out by the pinned active rays, 100 in all",
        "the seven dual vertices are exactly the active rays that define facets of that polytope",
        "78 points lie on two or more facets (the rays) and 21 in the relative interior of one facet",
        "the stated permutation is the computed one, an involution with 18 fixed points",
        "the four matched records join the pinned marks on the full 64-hex digest, parent, ray, star, cone count and seed",
        "the union of distinct canonical marks is 14: the 11 pinned marks and the 3 record-only digests",
    ):
        assert passed[name] is True, name


def test_mutation_swapping_two_primal_points_breaks_the_ordering():
    def mutate(primal, marks):
        pts = _primal_block(primal)["primal_points_N"]
        pts[5], pts[6] = pts[6], pts[5]

    assert "points 1 to 99 are the nonzero points in lexicographic order, as the ordering rule says" in _primal_mutated(mutate)


def test_mutation_moving_point_13_off_the_lattice_breaks_the_lattice_count():
    def mutate(primal, marks):
        _primal_block(primal)["primal_points_N"][13] = [-1, -1, 1, 5]

    assert "the list is the set of lattice points of the polytope cut out by the pinned active rays, 100 in all" in _primal_mutated(mutate)


def test_mutation_transposing_the_stated_involution_is_refused():
    def mutate(primal, marks):
        block = _primal_block(primal)
        block["dual_row_involution_T"] = [list(col) for col in zip(*block["dual_row_involution_T"])]

    assert "the stated involution is the lane's pinned exchange" in _primal_mutated(mutate)


def test_mutation_declaring_point_11_fixed_breaks_the_permutation():
    def mutate(primal, marks):
        perm = _primal_block(primal)["primal_point_permutation_under_T"]
        perm[11], perm[13] = 11, 13

    assert "the stated permutation is the computed one, an involution with 18 fixed points" in _primal_mutated(mutate)


def test_mutation_putting_the_interior_ray_among_the_dual_vertices_breaks_the_facets():
    def mutate(primal, marks):
        _primal_block(primal)["dual_vertices_M"][3] = [-2, -1, 0, 0]

    assert "the seven dual vertices are exactly the active rays that define facets of that polytope" in _primal_mutated(mutate)


def test_mutation_dropping_the_last_active_index_breaks_the_ray_set():
    def mutate(primal, marks):
        _primal_block(primal)["active_primal_ray_indices"].pop()

    assert "active_primal_ray_indices is exactly the set of those 78 rays, with no repeats" in _primal_mutated(mutate)


def test_mutation_moving_a_star_image_breaks_the_star_check():
    def mutate(primal, marks):
        _primal_block(primal)["key_case1_swaps"]["R11_star_image_indices"][0] = 4

    assert "the R11 and R13 star lists sit at their listed coordinates, and T carries each star onto the other" in _primal_mutated(mutate)


def test_mutation_changing_a_star_coordinate_breaks_the_star_check():
    def mutate(primal, marks):
        _primal_block(primal)["key_case1_swaps"]["R13_star_coords"][1] = [-1, -1, 0, 3]

    assert "the R11 and R13 star lists sit at their listed coordinates, and T carries each star onto the other" in _primal_mutated(mutate)


def test_mutation_changing_a_record_coordinate_breaks_the_record_check():
    def mutate(primal, marks):
        primal["d23_seven_star_crosswalk"]["records"][1]["target_ray_coord"] = [-1, -1, 1, 2]

    assert "the five KS_74_4_04 records put their target rays and star vertices at the listed coordinates" in _primal_mutated(mutate)


def test_mutation_sending_a_record_to_the_origin_breaks_the_ray_check():
    def mutate(primal, marks):
        record = primal["d23_seven_star_crosswalk"]["records"][0]
        record["target_ray"] = 0
        record["target_ray_coord"] = [0, 0, 0, 0]

    assert "every target ray and star vertex of those five records is one of the 78 rays" in _primal_mutated(mutate)


def test_mutation_changing_a_matched_digest_in_the_artifact_breaks_the_join():
    def mutate(primal, marks):
        primal["d23_seven_star_crosswalk"]["records"][1]["canonical_compact_fan_sha256"] = "0" * 64

    assert "the four matched records join the pinned marks on the full 64-hex digest, parent, ray, star, cone count and seed" in _primal_mutated(mutate)


def test_mutation_changing_a_pinned_mark_digest_breaks_the_join():
    def mutate(primal, marks):
        _mark(marks, "_782c8242")["primal_fan_sha256"] = "1" * 64

    assert "the four matched records join the pinned marks on the full 64-hex digest, parent, ray, star, cone count and seed" in _primal_mutated(mutate)


def test_mutation_copying_a_pinned_digest_into_an_unmatched_record_breaks_the_count():
    def mutate(primal, marks):
        primal["d23_seven_star_crosswalk"]["records"][0]["canonical_compact_fan_sha256"] = _mark(marks, "_782c8242")["primal_fan_sha256"]

    assert "the three unmatched records carry digests that no pinned mark has" in _primal_mutated(mutate)


def test_mutation_flipping_the_parity_claim_is_caught():
    def mutate(primal, marks):
        _primal_block(primal)["parity_t_1111_in_N_mod2_preserved"] = False

    assert "T preserves (1, 1, 1, 1) mod 2, as the parity claim says" in _primal_mutated(mutate)


def test_mutation_citing_other_marks_bytes_breaks_the_schema_check():
    def mutate(primal, marks):
        primal["case1_p2_marks_sha256"] = "0" * 64

    assert "the artifact has the pinned schema and cites the pinned Case I marks bytes" in _primal_mutated(mutate)


def test_mutation_changing_a_pinned_mark_dual_vertex_breaks_the_marks_agreement():
    def mutate(primal, marks):
        _mark(marks, "_782c8242")["dual_vertices_M"][0] = [1, 1, 1, 1]

    assert "the two pinned KS_74_4_04 marks carry the artifact's dual vertices" in _primal_mutated(mutate)


def test_mutation_inflating_the_summary_count_breaks_the_summary_check():
    def mutate(primal, marks):
        primal["d23_seven_star_crosswalk"]["additional_d23_only_marks_count"] = 2

    assert "the crosswalk summary counts agree with the records: 7 records, 6 distinct (polytope, ray) pairs, 4 exact matches and 3 record-only marks" in _primal_mutated(mutate)


def test_gcd_index_of_small_cones():
    assert cw._gcd_index(frozenset()) == 1
    assert cw._gcd_index(cw.IDENTITY4) == 1
    assert cw._gcd_index(((1, 0, 0, 0), (1, 2, 0, 0))) == 2


def test_mutation_understating_a_saturation_index_breaks_the_gcd_check():
    def mutate(six):
        orbit = next(o for o in six["orbit_checks"] if int(o["saturation_index"]) == 1)
        orbit["saturation_index"] = 2

    failed = _six_mutated(mutate)
    assert any("each exported saturation index is the gcd" in name for name in failed)


def test_mutation_dropping_a_surviving_index_breaks_the_survivor_check():
    def mutate(six):
        orbit = next(o for o in six["orbit_checks"] if len(o["surviving_support_indices_zero_based"]) >= 2)
        orbit["surviving_support_indices_zero_based"] = orbit["surviving_support_indices_zero_based"][1:]

    failed = _six_mutated(mutate)
    assert any("the exported surviving indices name exactly the six-monomial survivors" in name for name in failed)


def test_mutation_relabelling_the_circuit_orbit_breaks_the_label_counts():
    def mutate(six):
        orbit = next(o for o in six["orbit_checks"] if o["check"] == "unit_coefficient_circuit_product_nonunit")
        orbit["check"] = "independent_affine_columns"

    failed = _six_mutated(mutate)
    assert any("each orbit carries the label its surviving monomials dictate" in name for name in failed)


def test_mutation_breaking_the_circuit_relation_is_caught():
    def mutate(six):
        orbit = next(o for o in six["orbit_checks"] if o["check"] == "unit_coefficient_circuit_product_nonunit")
        orbit["primitive_affine_relation"][3] = 5

    failed = _six_mutated(mutate)
    assert any("the 2-cone's relation is the circuit" in name for name in failed)
    assert any("each dependent orbit's primitive affine relation" in name for name in failed)


def test_mutation_changing_the_discriminant_condition_is_caught():
    def mutate(six):
        six["discriminant"]["condition"] = "a^8 c^6 / b^14 = 1"

    failed = _six_mutated(mutate)
    assert any("the discriminant's a, b and c are the monomials" in name for name in failed)


def test_mutation_changing_a_hessian_entry_is_caught():
    def mutate(six):
        six["discriminant"]["log_hessian_normalized_at_monomial_values_relation"][0][0] = 169

    failed = _six_mutated(mutate)
    assert any("the exported normalized log-Hessian has determinant" in name for name in failed)


def test_mutation_moving_the_unit_witness_off_the_all_ones_point_is_caught():
    def mutate(six):
        six["unit_witness_support_coefficients"][0] = 2

    failed = _six_mutated(mutate)
    assert any("its unit witness has six coefficients equal to 1" in name for name in failed)
    assert any("the all-unit witness is off the discriminant" in name for name in failed)


def test_mutation_dropping_a_ray_from_the_critical_cone_is_caught():
    def mutate(six):
        six["discriminant"]["cone_rays_target_frame"] = six["discriminant"]["cone_rays_target_frame"][:1]

    failed = _six_mutated(mutate)
    assert any("the critical 2-cone is one of the 84 orbits" in name for name in failed)
    assert any("on the critical cone the other two monomials" in name for name in failed)


def test_mutation_using_the_mirror_action_as_the_dual_action_is_caught():
    def mutate(six):
        six["dual_monomial_row_action"] = six["mirror_ray_row_action"]

    failed = _six_mutated(mutate)
    assert any("the dual and mirror row actions are the transpose of T" in name for name in failed)


def test_mutation_raising_a_first_order_exponent_is_caught():
    def mutate(six):
        orbit = next(o for o in six["orbit_checks"] if o["check"] == "unique_normal_linear_term")
        orbit["normal_linear_exponents"][0] = 2

    failed = _six_mutated(mutate)
    assert any("each unique-first-order orbit names its one six-monomial" in name for name in failed)


def test_mutation_pairing_non_exchanged_indices_is_caught():
    def mutate(six):
        six["coefficient_equality_on_exchanged_support_indices"] = [0, 1]

    failed = _six_mutated(mutate)
    assert any("the coefficient-equality indices name an exchanged pair" in name for name in failed)


def test_invariant_factors_of_small_matrices():
    assert cw._invariant_factors([[2, 0], [0, 4]]) == (2, 4)
    assert cw._invariant_factors([[2, 4], [6, 8]]) == (2, 4)
    assert cw._invariant_factors([[1, 2], [2, 4]]) == (1,)
    assert cw._invariant_factors([[1, 0, 0], [0, 1, 0], [0, 0, 0]]) == (1, 1)


def _sign_failed(translation=cw.TRANSLATION, mutate=lambda six: None):
    _, six = _six_objects()
    mutate(six)
    return _failed(cw.replay_sign_branches(six, translation))


def test_the_sign_branch_checks_pass_on_the_pinned_inputs_by_name():
    _, six = _six_objects()
    results = cw.replay_sign_branches(six)
    prefixes = (
        "the translation (zeta, zeta, zeta^-2, zeta^2)",
        "the exchange swaps the pair and fixes the other four monomials",
        "the circuit (8, -7, -7, 6) has multiplier product +1",
        "the critical specialization (8, -7, -7, 6, 1, 1)",
        "the five coefficient weights (a, m, c, u1, u2)",
        "the sixteenth-root translations that commute with the exchange",
    )
    assert len(results) == len(prefixes) == 6
    for prefix, (name, passed, _) in zip(prefixes, results):
        assert name.startswith(prefix) and passed is True, name


def test_mutation_translating_by_a_different_exponent_is_caught():
    failed = _sign_failed(translation=(1, 1, -2, 1))
    assert any("the translation (zeta, zeta, zeta^-2, zeta^2)" in name for name in failed)
    assert any("the exchange swaps the pair and fixes the other four monomials" in name for name in failed)


def test_mutation_translation_that_fixes_the_pair_is_caught():
    failed = _sign_failed(translation=(2, 2, -4, 4))
    assert any("the translation (zeta, zeta, zeta^-2, zeta^2)" in name for name in failed)
    assert any("the critical specialization (8, -7, -7, 6, 1, 1)" in name for name in failed)


def test_mutation_unequal_pair_in_the_specialization_is_caught():
    def mutate(six):
        six["discriminant"]["critical_specialization"]["support_coefficients"][2] = 7

    failed = _sign_failed(mutate=mutate)
    assert any("the critical specialization (8, -7, -7, 6, 1, 1)" in name for name in failed)


def test_mutation_moving_the_discriminant_constant_is_caught():
    def mutate(six):
        six["discriminant"]["critical_specialization"]["support_coefficients"][3] = 5

    failed = _sign_failed(mutate=mutate)
    assert any("the critical specialization (8, -7, -7, 6, 1, 1)" in name for name in failed)


def test_reproduce_runs_the_crosswalk_replay_on_the_pinned_inputs():
    import reproduce as rp

    assert rp.crosswalk_problems() == []


def test_reproduce_reports_each_failed_crosswalk_check(monkeypatch):
    import reproduce as rp

    monkeypatch.setattr(cw, "replay", lambda *args, **kwargs: [("forced check", False, "forced detail")])
    assert rp.crosswalk_problems() == ["forced check | forced detail"]


def test_reproduce_reports_a_changed_pinned_input_instead_of_passing(monkeypatch):
    import reproduce as rp

    message = "voxel_ks74_4_04_six_monomial_even_mirror.json: sha256 0 is not the pinned 1"

    def refuse(*args, **kwargs):
        raise ValueError(message)

    monkeypatch.setattr(cw, "replay", refuse)
    assert rp.crosswalk_problems() == [message]


def _voxel_smith_failed(rows=cw.VOXEL_SMITH_ROWS, kernel=cw.VOXEL_SMITH_KERNEL, mutate=lambda six: None):
    _, six = _six_objects()
    mutate(six)
    return _failed(cw.replay_voxel_smith(six, rows=rows, kernel=kernel))


def test_the_voxel_smith_checks_pass_on_the_pinned_inputs_by_name():
    _, six = _six_objects()
    results = cw.replay_voxel_smith(six)
    prefixes = (
        "the pair's first three exponents agree",
        "the rows (1, first three exponents)",
        "subtracting the first row from the other four",
        "the invariant factors of voxel's 5 x 4 matrix",
        "(4, -7, 3, 0, 0) is a primitive relation among the five rows",
        "the D39 affine matrix of (a, m, c, u1, u2)",
        "the six monomials have affine invariant factors",
    )
    assert len(results) == len(prefixes) == 7
    for prefix, (name, passed, _) in zip(prefixes, results):
        assert name.startswith(prefix) and passed is True, name


def test_mutation_changed_voxel_row_is_caught():
    rows = ((1, -1, -1, -1), (1, -1, -1, 3), (1, -1, -1, 6), (1, -1, 3, 0), (1, 1, -1, -1))
    failed = _voxel_smith_failed(rows=rows)
    assert any(name.startswith("the rows (1, first three exponents)") for name in failed)
    assert any(name.startswith("subtracting the first row from the other four") for name in failed)
    assert any("is a primitive relation among the five rows" in name for name in failed)


def test_mutation_wrong_or_nonprimitive_kernel_is_caught():
    assert any("is a primitive relation among the five rows" in name
               for name in _voxel_smith_failed(kernel=(4, -7, 3, 0, 1)))
    assert any("is a primitive relation among the five rows" in name
               for name in _voxel_smith_failed(kernel=(8, -14, 6, 0, 0)))


def test_mutation_unequal_pair_restriction_is_caught():
    def mutate(six):
        six["support_in_common_frame"][2][0] = 0

    failed = _voxel_smith_failed(mutate=mutate)
    assert any(name.startswith("the pair's first three exponents agree") for name in failed)


def test_the_orbit_substitution_checks_pass_on_the_pinned_rows_by_name():
    results = cw.replay_orbit_substitution()
    prefixes = (
        "the substitution z3 = A C / B^2 gives",
        "the roots z1^2 = V/A and z2^4 = U/(A z3)",
        "the stabilizer of the all-ones coefficient point",
    )
    assert len(results) == len(prefixes) == 3
    for prefix, (name, passed, _) in zip(prefixes, results):
        assert name.startswith(prefix) and passed is True, name


def test_mutation_wrong_relation_breaks_the_substitution():
    failed = _failed(cw.replay_orbit_substitution(relation=(4, -7, 2, 0, 0)))
    assert any(name.startswith("the substitution z3 = A C / B^2 gives") for name in failed)
    assert any(name.startswith("the roots z1^2 = V/A and z2^4 = U/(A z3)") for name in failed)


def test_mutation_changed_row_breaks_the_root_substitution():
    rows = ((1, -1, -1, -1), (1, -1, -1, 2), (1, -1, -1, 6), (1, -1, 3, 1), (1, 1, -1, -1))
    failed = _failed(cw.replay_orbit_substitution(rows=rows))
    assert any(name.startswith("the roots z1^2 = V/A and z2^4 = U/(A z3)") for name in failed)


DUAL_FACE_NAMES = (
    "the facets through the two points are four, and their common lattice points are the two points alone, so their minimal face is the edge",
    "the M-side dual face of the edge has exactly the five pinned lattice points: the four facet normals and the interior point (-2, -1, 0, 0)",
    "the dual face is two-dimensional, as the dual of an edge must be",
)


def test_the_dual_face_checks_pass_on_the_pinned_list_by_name():
    results = cw.replay_dual_face(sj.load(str(cw.PRIMAL)))
    assert [name for name, _, _ in results] == list(DUAL_FACE_NAMES)
    assert all(passed is True for _, passed, _ in results)


def test_mutation_another_second_point_breaks_the_dual_face():
    assert DUAL_FACE_NAMES[1] in _failed(cw.replay_dual_face(sj.load(str(cw.PRIMAL)), second=98))


def test_mutation_wrong_expected_point_breaks_only_the_dual_face_points():
    expected = (cw.PULSAR_DUAL_FACE - {(0, 0, 0, 1)}) | {(0, 0, 1, 0)}
    assert _failed(cw.replay_dual_face(sj.load(str(cw.PRIMAL)), expected=expected)) == [DUAL_FACE_NAMES[1]]


def _critical_failed(translation=cw.TRANSLATION, points=cw.CRITICAL_POINTS, mutate=lambda six: None):
    _, six = _six_objects()
    mutate(six)
    return _failed(cw.replay_critical_orbit(six, translation, points))


CRITICAL_PREFIXES = (
    "the export's a and c and exchanged pair",
    "the three ratios of the circuit values",
    "at (a, b, c) = (8, -7, 6)",
    "at (a, b, c) = (8, 7, 6)",
    "at (a, b, c) = (8/7, 1, -6/7)",
    "at (a, b, c) = (8/7, 1, 6/7)",
    "at (a, b, c) = (24/5, -21/5, 18/5)",
    "at (a, b, c) = (1, 1, 1)",
    "I = -K at (8, -7, 6)",
    "I = +K at (8, 7, 6)",
    "the discriminant a^8 c^6 / b^14",
    "the translation (zeta, zeta, zeta^-2, zeta^2) carries",
    "the translation carries the point (1, 1)",
    "a^4 c^3 / b^7 is multiplied by",
    "the b pair stays equal",
    "the coefficients of u2 and a keep their ratio",
    "over all sixteenth-root exponent vectors",
    "the translation (zeta, zeta, zeta^-2, zeta^2), with exponent vector",
    "every admissible z1 is a primitive sixteenth root",
    "no real rescaling flips I",
)


def test_the_critical_orbit_checks_pass_on_the_pinned_inputs_by_name():
    _, six = _six_objects()
    results = cw.replay_critical_orbit(six)
    assert len(results) == len(CRITICAL_PREFIXES) == 20
    for prefix, (name, passed, _) in zip(CRITICAL_PREFIXES, results):
        assert name.startswith(prefix) and passed is True, name


def test_mutation_wrong_orbit_exponents_are_caught():
    points = (((8, -7, 6), (0, 2, 4)),) + cw.CRITICAL_POINTS[1:]
    assert any(name.startswith("at (a, b, c) = (8, -7, 6)") for name in _critical_failed(points=points))


def test_mutation_claimed_orbit_off_the_discriminant_locus_is_caught():
    points = cw.CRITICAL_POINTS[:5] + (((1, 1, 1), (0, 2, 4, 6)),)
    failed = _critical_failed(points=points)
    assert [name.split(":")[0] for name in failed] == ["at (a, b, c) = (1, 1, 1)"]


def test_mutation_translation_that_keeps_the_sign_is_caught():
    failed = _critical_failed(translation=(1, 1, -2, 4))
    assert any(name.startswith("a^4 c^3 / b^7 is multiplied by") for name in failed)
    assert any(name.startswith("the translation (zeta, zeta, zeta^-2, zeta^2) carries") for name in failed)
    assert any(name.startswith("the translation (zeta, zeta, zeta^-2, zeta^2), with exponent vector") for name in failed)


def test_mutation_translation_that_moves_the_pair_is_caught():
    failed = _critical_failed(translation=(1, 1, -2, 1))
    assert any(name.startswith("the b pair stays equal") for name in failed)
    assert any(name.startswith("the translation (zeta, zeta, zeta^-2, zeta^2) carries") for name in failed)


def test_mutation_translation_that_breaks_the_u2_ratio_is_caught():
    failed = _critical_failed(translation=(2, 2, -4, 2))
    assert any(name.startswith("the coefficients of u2 and a keep their ratio") for name in failed)
    assert any(name.startswith("the translation (zeta, zeta, zeta^-2, zeta^2), with exponent vector") for name in failed)


def test_mutation_wrong_role_for_c_is_caught():
    def mutate(six):
        six["discriminant"]["coefficient_roles"]["c"] = six["discriminant"]["coefficient_roles"]["a"]

    assert any(name.startswith("the export's a and c and exchanged pair") for name in _critical_failed(mutate=mutate))


def test_cyclotomic_normal_forms_and_galois_orbits():
    x = cw._c8(1, 1)
    assert cw._c8_pow(x, 4) == (Fraction(-1), 0)
    assert cw._c8_mul(x, cw._c8_inv(x)) == cw._c8(1, 0)
    assert cw._c8_inv(x) == cw._c8(-1, 3)
    assert cw._c8_galois(x, 3) == cw._c8(1, 3) and cw._c8_galois(x, 7) == cw._c8(-1, 3)
    i_point = (cw._c8(1, 2), cw._c8(1, 2))
    neg_i_point = (cw._c8(-1, 2), cw._c8(-1, 2))
    one = (cw._c8(1, 0), cw._c8(1, 0))
    assert sorted(len(o) for o in cw._galois_orbits({i_point, neg_i_point, one})) == [1, 2]


def test_zeta16_characters_are_eighth_roots_only_for_even_exponents():
    assert cw._zeta16_c8(2) == cw._c8(1, 1)
    assert cw._zeta16_c8(-2) == cw._c8(1, 7)
    assert cw._zeta16_c8(1) is None
