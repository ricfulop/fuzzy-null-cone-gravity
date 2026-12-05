"""Replay of voxel's dual-mirror fan crosswalk for KS_74_4_04 (boards #1948 and #1955; decision D29).

Voxel's export, schema wave25-dual-mirror-fan-crosswalk/v1 from B6b commit fcc57db5, is pinned here byte for byte as
inputs/voxel_ks74_4_04_dual_mirror_fan_crosswalk.json (sha256 832e4be6...5ddd). The replay checks its fan-level claims
against the lane's own pinned inputs: the bridge's U and the handoff's KS_74_4_04 vertices. All arithmetic is exact
integer arithmetic.

Checks: the frame map is the pinned U with det 1; each mirror fan has eight active rays, its stated cone count and
normalized volume 34 (the sum of |det| over its cones); mapping the source cones by U gives 13 shared cones, 2
source-only and 3 target-only cones, each list as exported; the replaced cones have volume 5 on each side; the five
circuit rays satisfy the exported affine relation with weights (1, -2, -2, 4, -1); each fan's cones form a closed
pseudomanifold (every triangle lies in exactly two cones) with Euler characteristic 0; and the target's active rays
lie on the boundary of conv(dual_vertices_M), with the ninth boundary point (-1, 0, 0, 0) not a fan ray.

Not replayed: voxel's chamber-level claims (board #1953: Mori chambers and GV continuation) and period and flux
transport. Those rest on B6b's toric code, which this lane does not pin.
"""

from __future__ import annotations

import hashlib
import itertools
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import strict_json as sj  # noqa: E402

EXPORT =HERE / "inputs" / "voxel_ks74_4_04_dual_mirror_fan_crosswalk.json"
EXPORT_SHA256 = "832e4be67684b1063dfdd856f83c0464c821333751f84a8b612e4ba2f5d95ddd"
BRIDGE = HERE / "inputs" / "prism_b1b_sl4z_bridge_ks74_4_04.json"
HANDOFF = HERE / "inputs" / "prism_b1b_to_b2_handoff.json"
TARGET = "KS_74_4_04"
SCHEMA = "wave25-dual-mirror-fan-crosswalk/v1"
SOURCE_COMMIT = "fcc57db5"
ACTIVE_TARGET = frozenset(
    {(-4, -2, 0, -1), (-3, -1, -2, 1), (-2, -1, 0, 0), (-1, -1, 2, -1),
     (0, 0, 0, 1), (0, 0, 1, 0), (0, 1, 0, 0), (1, 0, 0, 0)}
)
FACET_POINT = (-1, 0, 0, 0)
CIRCUIT_RAYS = ((-2, -1, 0, 0), (-1, -1, 2, -1), (0, 0, 0, 1), (0, 0, 1, 0), (0, 1, 0, 0))
WEIGHTS = (1, -2, -2, 4, -1)


def _det(rows):
    n = len(rows)
    if n == 1:
        return rows[0][0]
    return sum((-1) ** j * rows[0][j] * _det([row[:j] + row[j + 1:] for row in rows[1:]]) for j in range(n))


def _vecmat(v, a):
    return tuple(sum(v[i] * a[i][j] for i in range(len(a))) for j in range(len(a[0])))


def _transpose(a):
    return tuple(tuple(row[j] for row in a) for j in range(len(a[0])))


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _ints(rows):
    return tuple(tuple(int(x) for x in row) for row in rows)


def _cones(fan):
    return tuple(_ints(cone) for cone in fan["maximal_cones_by_ray_coordinates_M"])


def _active(fan):
    return frozenset(tuple(int(x) for x in ray) for ray in fan["active_rays_M"])


def _pseudomanifold(cones):
    """True when every triangle lies in exactly two cones, on 8 vertices, with Euler characteristic 0."""
    triangles = {}
    for cone in cones:
        for tri in itertools.combinations(sorted(cone), 3):
            triangles[tri] = triangles.get(tri, 0) + 1
    edges = {e for cone in cones for e in itertools.combinations(sorted(cone), 2)}
    vertices = {v for cone in cones for v in cone}
    chi = len(vertices) - len(edges) + len(triangles) - len(cones)
    return set(triangles.values()) == {2} and chi == 0 and len(vertices) == 8


def replay_objects(export, bridge, handoff):
    """Run the fan-level checks on parsed objects; returns (name, passed, detail) triples."""
    results = []

    def check(name, passed, detail=""):
        results.append((name, bool(passed), detail))

    frame = export["frame_map"]
    U = _ints(frame["matrix_U"])
    check("export schema and source commit are the pinned ones",
          export.get("schema") == SCHEMA and export.get("source_commit") == SOURCE_COMMIT)
    check("frame map is the lane's pinned bridge U", U == _ints(bridge["sl4z_matrix_U"]))
    check("frame map has det U = 1", _det(U) == 1 and int(frame["det_U"]) == 1, _det(U))
    check("frame map convention is v_target = v_source @ U",
          frame["source_to_target"] == "row vectors v_target = v_source @ U")

    src, tgt = export["source_mirror_fan"], export["target_mirror_fan"]
    src_cones, tgt_cones = _cones(src), _cones(tgt)
    src_active, tgt_active = _active(src), _active(tgt)
    check("cone counts are 15 (source) and 16 (target), as stated",
          (len(src_cones), len(tgt_cones)) == (15, 16)
          and (int(src["maximal_cone_count"]), int(tgt["maximal_cone_count"])) == (15, 16),
          (len(src_cones), len(tgt_cones)))
    check("each fan has 8 active rays", len(src_active) == 8 and len(tgt_active) == 8,
          (len(src_active), len(tgt_active)))
    check("target active rays are the pinned eight", tgt_active == ACTIVE_TARGET)
    check("the ninth boundary point (-1, 0, 0, 0) is not a fan ray",
          FACET_POINT not in src_active and FACET_POINT not in tgt_active)
    check("cones are four distinct rays and no cone repeats",
          all(len(set(c)) == 4 for c in src_cones + tgt_cones)
          and len({frozenset(c) for c in src_cones}) == 15
          and len({frozenset(c) for c in tgt_cones}) == 16)
    check("cone rays are active rays of their own fan, and together they are all of them",
          all(set(c) <= src_active for c in src_cones) and all(set(c) <= tgt_active for c in tgt_cones)
          and set().union(*src_cones) == src_active and set().union(*tgt_cones) == tgt_active)

    vol_src = sum(abs(_det(c)) for c in src_cones)
    vol_tgt = sum(abs(_det(c)) for c in tgt_cones)
    check("normalized volume is 34 on both sides, computed and exported",
          (vol_src, vol_tgt) == (34, 34) and (int(src["normalized_volume"]), int(tgt["normalized_volume"])) == (34, 34),
          (vol_src, vol_tgt))

    cand = next(c for c in handoff["candidates"] if c["polytope_id"] == TARGET)
    prim = _ints(cand["primal_vertices"])
    prim_src = tuple(_vecmat(p, _transpose(U)) for p in prim)
    check("target active rays lie on the boundary of conv(dual_vertices_M)",
          all(min(_dot(p, r) for p in prim) == -1 for r in tgt_active))
    check("source active rays lie on the boundary of the pulled-back source polytope",
          all(min(_dot(p, r) for p in prim_src) == -1 for r in src_active))
    check("source active rays map onto the target active rays under U",
          {_vecmat(r, U) for r in src_active} == set(tgt_active))

    mapped = {frozenset(_vecmat(r, U) for r in c) for c in src_cones}
    target = {frozenset(c) for c in tgt_cones}
    shared, src_only, tgt_only = mapped & target, mapped - target, target - mapped
    check("13 shared maximal cones under U", len(shared) == 13, len(shared))
    check("2 source-only and 3 target-only cones", (len(src_only), len(tgt_only)) == (2, 3),
          (len(src_only), len(tgt_only)))

    cmp = export["comparison_in_target_M_frame"]
    check("exported shared, source-only and target-only lists equal the computed sets",
          {frozenset(_ints(c)) for c in cmp["shared_maximal_cones"]} == shared
          and {frozenset(_ints(c)) for c in cmp["source_only_cones"]} == src_only
          and {frozenset(_ints(c)) for c in cmp["target_only_cones"]} == tgt_only)
    vol_src_only = sum(abs(_det(tuple(c))) for c in src_only)
    vol_tgt_only = sum(abs(_det(tuple(c))) for c in tgt_only)
    check("replaced cones have volume 5 on each side, as exported",
          (vol_src_only, vol_tgt_only) == (5, 5) and int(cmp["local_volume_each_side"]) == 5,
          (vol_src_only, vol_tgt_only))

    rays = tuple(tuple(int(x) for x in r) for r in cmp["circuit_rays_sorted"])
    w = tuple(int(x) for x in cmp["primitive_affine_circuit_weights"])
    check("circuit rays are the pinned five, and the weights are (1, -2, -2, 4, -1)",
          rays == CIRCUIT_RAYS and w == WEIGHTS)
    relation = [sum(w[i] * rays[i][k] for i in range(5)) for k in range(4)]
    check("affine relation: sum w_i v_i = 0 with sum w = 0", relation == [0, 0, 0, 0] and sum(w) == 0, relation)
    replaced = src_only | tgt_only
    check("replaced cones use only the five circuit rays and together cover them",
          all(set(c) <= set(CIRCUIT_RAYS) for c in replaced) and set().union(*replaced) == set(CIRCUIT_RAYS))

    check("source cones form a closed pseudomanifold with Euler characteristic 0", _pseudomanifold(src_cones))
    check("target cones form a closed pseudomanifold with Euler characteristic 0", _pseudomanifold(tgt_cones))
    return results


def replay(export_path=EXPORT, bridge_path=BRIDGE, handoff_path=HANDOFF):
    """Replay the export. Refuses an export whose bytes are not the pinned bytes."""
    digest = hashlib.sha256(Path(export_path).read_bytes()).hexdigest()
    if digest != EXPORT_SHA256:
        raise ValueError(f"{Path(export_path).name}: sha256 {digest} is not the pinned {EXPORT_SHA256}")
    export = sj.load(str(export_path))
    bridge = sj.load(str(bridge_path))
    handoff = sj.load(str(handoff_path))
    digests = []
    for key, path, label in (
        ("inputs/sl4z_bridge_ks74_4_04.json", bridge_path, "bridge"),
        ("inputs/b1b_to_b2_handoff.json", handoff_path, "handoff"),
    ):
        local = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        pinned_by_export = export["source_input_sha256"][key]
        digests.append((f"B6b's {label} digest equals the lane's {label} file", local == pinned_by_export,
                        local[:8]))
    return digests + replay_objects(export, bridge, handoff)


def main():
    results = replay()
    for name, passed, detail in results:
        suffix = f" | {detail}" if detail != "" else ""
        print(("PASS " if passed else "FAIL ") + name + suffix)
    passed = sum(1 for _, ok, _ in results if ok)
    verdict = "PASS" if passed == len(results) else "FAIL"
    print(f"crosswalk replay: {verdict} | checks {passed}/{len(results)}")
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
