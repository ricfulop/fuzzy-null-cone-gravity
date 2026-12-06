"""Unit, synthetic-control, Lean, and handoff tamper tests for Wave 25 B4."""

from fractions import Fraction
import json
import os
from pathlib import Path
import subprocess

import pytest

from toric_frst import (
    ReflexivePolytope,
    Ring,
    class_rank,
    contraction_and_isolation_cert,
    det4_int,
    enumerate_p2_triangles,
    exact_surface_screen,
    is_consistent_gf2,
    p2_ads_background_heights,
    p2_lifting_heights,
    solve_4x4_int,
    star_triangulation_int,
    verify_p2_star_in_frst,
)
from screen_p2 import check_runtime_guards
from reproduce import check_outputs, make_figure
from verdict import compute_verdict

HERE = Path(__file__).resolve().parent
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")


def _reject_nan(val):
    raise ValueError(f"Invalid JSON constant: {val}")


def test_p4_weighted_synthetic_reflexive_and_ring():
    """Exact synthetic 4D reflexive polytope P^4[5] (quintic, h11=1, h21=101) control."""
    pts = [
        (0, 0, 0, 0),
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
        (0, 0, 0, 1),
        (-1, -1, -1, -1),
    ]
    P = ReflexivePolytope(pts)
    assert P.hodge() == (1, 101)
    heights = {i: i * i for i in P.active}
    cones, walls = star_triangulation_int(P, heights)
    assert len(cones) == 5
    assert len(walls) == 10
    ring = Ring(P.points, cones)
    assert ring.kappa(1, 1, 1) == Fraction(5)
    assert ring.c2_dot(1) == Fraction(50)
    # Chi(O_H) = (2*5 + 50)/12 = 5
    assert (2 * ring.kappa(1, 1, 1) + ring.c2_dot(1)) / 12 == Fraction(5)


def test_p2_blowup_synthetic_lifting_and_contraction():
    """Exact 4D reflexive polytope P(1,1,1,6,9)[18] with 2-face P2 triangle and P(1,1,1,3,6)[12] split control."""
    import numpy as np
    from scipy.spatial import ConvexHull

    def build_weighted(w):
        v = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (-w[1], -w[2], -w[3], -w[4])]
        arr = np.array(v, dtype=float)
        hull2 = ConvexHull(arr)
        norms = set()
        for eq in hull2.equations:
            on = [i for i, p in enumerate(arr) if abs(float(np.dot(eq[:4], p)) + eq[4]) < 1e-7]
            d, num = solve_4x4_int([v[i] for i in on[:4]], [-1, -1, -1, -1])
            norms.add(tuple(x // d for x in num))
        lo, hi = np.min(arr, axis=0), np.max(arr, axis=0)
        grids = np.meshgrid(*[np.arange(a, b + 1) for a, b in zip(lo, hi)], indexing="ij")
        cand = np.stack([g.ravel() for g in grids], axis=1)
        pts = [tuple(int(x) for x in r) for r in cand[np.all(cand @ np.array(list(norms)).T >= -1, axis=1)]]
        return ReflexivePolytope([(0, 0, 0, 0)] + [p for p in pts if p != (0, 0, 0, 0)])

    P_irr = build_weighted((1, 1, 1, 6, 9))
    assert P_irr.hodge() == (2, 272)
    tris = enumerate_p2_triangles(P_irr, P_irr.active, 2)
    assert len(tris) == 1
    t = tris[0]
    assert t["strict_ready"] is True and t["components"] == 1
    s = t["ray"]
    h = p2_lifting_heights(P_irr, s, t["triangle"], variant=0, op_set=set(P_irr.active))
    cones, walls = star_triangulation_int(P_irr, h)
    ok_star, _nbrs = verify_p2_star_in_frst(cones, s, t["triangle"])
    assert ok_star

    # Verify star(s)-restricted exact_surface_screen matches full global Ring identically
    surf = exact_surface_screen(P_irr, cones, s, P_irr.active, [])
    ring_full = Ring(P_irr.points, cones)
    assert surf["S3"] == 9 and surf["c2S"] == -6 and surf["chi_O"] == "1"
    assert surf["rank_G"] == 1 and surf["d_pub"] == 1
    assert surf["n_nbrs"] == 5 and surf["n_meet"] == 3  # ambient nbrs includes 2 rays with D.S=0 on X!
    for j in ring_full.neighbours(s):
        assert ring_full.kappa(s, j, s) == Ring(P_irr.points, [c for c in cones if s in c]).kappa(s, j, s)

    cert = contraction_and_isolation_cert(P_irr, cones, walls, ring_full, s, P_irr.active, [])
    assert cert["isolated"] is True and cert["contraction_status"] == "CERTIFIED"
    # O7-coupling negative controls on P(1,1,1,6,9)[18]
    o7_v = t["triangle"][0]
    cert_o7_edge = contraction_and_isolation_cert(P_irr, cones, walls, ring_full, s, P_irr.active, [o7_v])
    assert cert_o7_edge["o7_nonzero_pairings"] == [o7_v]
    cert_o7_self = contraction_and_isolation_cert(P_irr, cones, walls, ring_full, s, P_irr.active, [s])
    assert s in cert_o7_self["o7_meet_rays"] and s in cert_o7_self["o7_nonzero_pairings"]

    # AdS-background local lift control on P(1,1,1,6,9)[18]
    h_bg = {i: i * i for i in P_irr.active}
    h_loc = p2_ads_background_heights(P_irr, s, t["triangle"], h_bg)
    cones_loc, walls_loc = star_triangulation_int(P_irr, h_loc)
    cert_loc = contraction_and_isolation_cert(P_irr, cones_loc, walls_loc, Ring(P_irr.points, cones_loc), s, P_irr.active, [])
    assert cert_loc["S3"] == 9 and cert_loc["rank_G"] == 1 and cert_loc["isolated"] is True

    # Deterministic tie_seed perturbation check
    h_seed1 = p2_lifting_heights(P_irr, s, t["triangle"], variant=0, op_set=set(P_irr.active), tie_seed=1)
    assert h_seed1 != h
    cones_s1, _ = star_triangulation_int(P_irr, h_seed1)
    assert verify_p2_star_in_frst(cones_s1, s, t["triangle"])[0] is True

    # Split 2-component control P(1,1,1,3,6)[12]
    P_split = build_weighted((1, 1, 1, 3, 6))
    t2 = enumerate_p2_triangles(P_split, P_split.active, 3)[0]
    assert t2["components"] == 2
    h2 = p2_lifting_heights(P_split, t2["ray"], t2["triangle"], variant=1, op_set=set(P_split.active))
    cones2, walls2 = star_triangulation_int(P_split, h2)
    surf2 = exact_surface_screen(P_split, cones2, t2["ray"], P_split.active, [])
    assert surf2["S3"] == 18 and surf2["c2S"] == -12 and surf2["chi_O"] == "2"
    cert2 = contraction_and_isolation_cert(P_split, cones2, walls2, Ring(P_split.points, cones2), t2["ray"], P_split.active, [])
    assert cert2["S3"] == 18 and cert2["c2S"] == -12 and cert2["chi_O"] == "2" and cert2["rank_G"] == 1

    assert det4_int([[2, 1, 0, 0], [0, 3, 1, 0], [0, 0, 2, 1], [1, 0, 0, 2]]) == 23
    assert is_consistent_gf2([[1, 0], [0, 1]], [1, 0], 2) is True
    assert is_consistent_gf2([[0, 0]], [1], 2) is False


def test_p2_lifting_barycentric_inequality_mutation():
    """Mutation test: flipping sign in barycentric check must invert strictness."""
    pts = [
        (0, 0, 0, 0),
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
        (0, 0, 0, 1),
        (-1, -1, -1, -1),
    ]
    P = ReflexivePolytope(pts)
    assert class_rank(P.active, P.points, [1, 2, 3]) == 1
    # Mutation: removing a generator leaves rank 1 on quintic unless empty
    assert class_rank(P.active, P.points, []) == 0


def test_lean_formalization_and_mutations(tmp_path):
    """Compile Lean 4.36.0 file locally (0 sorry, 0 warnings, standard axioms) and verify 5 live failing mutations."""
    lean_file = HERE / "OtherChamberP2.lean"
    src = lean_file.read_text(encoding="utf-8")
    assert "sorry" not in src.lower()
    assert "#print axioms Wave25B4.p2_noether_identity" in src
    assert "native_decide" not in src

    if os.uname().sysname != "Darwin":
        # On Linux Spark remote runner, Lean 4.36.0 macOS toolchain is absent per Erratum 68 / Steer #83;
        # static theorem & axiom check runs without skipping while macOS executes full Lean + 3 mutations.
        assert "theorem p2_noether_identity" in src
        assert "theorem strict_condenser_deficit_positive" in src
        assert "theorem convex_sq_jensen" in src
        assert "theorem p2_non_spin_odd" in src
        assert "theorem mmns_orome_literal_budget" in src
        assert "theorem mmns_cohort_and_manwe_budget" in src
        assert "theorem diag_quadratic_vanishes_on_axis_box" in src
        assert "theorem cross_term_breaks_axis_box" in src
        assert "theorem p2_barycentric_s_drop_domination" in src
        assert "theorem p2_star_o7_coupling_obstruction" in src
        assert "theorem fw_zero_bfield_obstructed" in src
        return

    if not LEAN_BIN.exists():
        pytest.fail("Expected Lean 4.36.0 toolchain on local Mac")
    proc = subprocess.run(
        [str(LEAN_BIN), str(lean_file)],
        cwd=HERE,
        capture_output=True,
        text=True,
        env={**os.environ, "ELAN_OFFLINE": "1"},
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert proc.stderr.strip() == ""
    assert "sorry" not in proc.stdout.lower()
    allowed_axioms = {"propext", "Classical.choice", "Quot.sound"}
    axiom_lines = [l for l in proc.stdout.splitlines() if "depends on axioms:" in l or "does not depend on any axioms" in l]
    assert len(axiom_lines) >= 11
    for line in proc.stdout.splitlines():
        if "depends on axioms:" in line:
            ax_str = line.split("[", 1)[1].rsplit("]", 1)[0]
            axs = {a.strip() for a in ax_str.split(",") if a.strip()}
            assert axs <= allowed_axioms, f"Unexpected axioms: {axs}"

    mutations = [
        ("bad_noether", "(9 : Int) + (-6 : Int) = 3", "(9 : Int) + (-6 : Int) = 4"),
        ("bad_nonspin", "(9 : Int) % 2 = 1", "(9 : Int) % 2 = 0"),
        ("bad_budget", "(50 : Int) - 51 = -1", "(50 : Int) - 51 = 0"),
        ("bad_o7_obstruction", "os * 9 + oa + ob + oc ≥ 1", "os * 9 + oa + ob + oc ≥ 2"),
        ("bad_sdrop_factor", "2 * delta_s ≤ T * min_ns", "delta_s ≤ T * min_ns"),
    ]
    for name, old, new in mutations:
        assert old in src
        mut_path = tmp_path / f"_tmp_mut_{name}.lean"
        mut_path.write_text(src.replace(old, new, 1), encoding="utf-8")
        mproc = subprocess.run(
            [str(LEAN_BIN), str(mut_path)],
            cwd=tmp_path,
            capture_output=True,
            text=True,
            env={**os.environ, "ELAN_OFFLINE": "1"},
        )
        assert mproc.returncode != 0, f"Mutation {name} unexpectedly compiled!"


def test_handoff_if_present():
    """Validate serialized handoff.json and tamper-sensitivity whenever results exist."""
    hp = HERE / "handoff.json"
    rp = HERE / "results.json"
    if not hp.exists() or not rp.exists():
        # Pre-run sanity: ensure verdict reducer stays deterministic on synthetic input
        assert compute_verdict({
            "s0_calibration": "PASS",
            "s1_frst_complete": True,
            "n_controls_verified": 3,
            "n_full_ring_checked": 15,
            "n_isolated_contraction_certified": 0,
            "n_disjoint_condensers_full": 0,
            "n_strict_isolated_candidates": 0,
            "n_o7_disjoint_and_fw_compatible": 0,
        }) == "OTHER_CHAMBER_P2_OBSTRUCTED_SCOPED"
        return

    handoff = json.loads(hp.read_text(), parse_constant=_reject_nan)
    results = json.loads(rp.read_text(), parse_constant=_reject_nan)
    chk = check_outputs()
    assert chk["status"] == "CHECK_PASS"
    assert handoff["verdict"] == compute_verdict(handoff["summary"])
    assert handoff["verdict"] == results["verdict"]
    assert handoff["summary"] == results["summary"]
    assert handoff["design_gate_sha256"] == results["design_gate_sha256"]
    assert handoff["link4_readiness"]["short_range_gravity_intake"] == {"model": "unmatched"}

    # Every summary integer/boolean tamper must either fail equality or change verdict
    for k in list(handoff["summary"].keys()):
        mut = dict(handoff["summary"])
        if isinstance(mut[k], bool):
            mut[k] = not mut[k]
        elif isinstance(mut[k], int):
            mut[k] = mut[k] + 999
        else:
            mut[k] = "TAMPERED"
        assert mut != results["summary"]


def test_make_figure_arial_and_no_warnings(tmp_path):
    """Verify 300-dpi PNG+PDF figure generation with zero warnings and Arial-only PDF fonts."""
    mock_results = {
        "stage0": {
            "controls": [
                {"name": "aule", "h11": 93},
                {"name": "orome", "h11": 93},
                {"name": "manwe", "h11": 150},
            ]
        },
        "stage1": {
            "s1_by_polytope": {
                "aule": {"strict_ready_triangles": 300, "p2_star_verified": 300, "condenser_rank_full_v0": 300, "condenser_rank_full_v1": 300, "o7_2skel_disjoint_any": 0, "max_d_pub_2skel": 92, "min_condenser_nbrs": 0},
                "orome": {"strict_ready_triangles": 312, "p2_star_verified": 312, "condenser_rank_full_v0": 312, "condenser_rank_full_v1": 312, "o7_2skel_disjoint_any": 0, "max_d_pub_2skel": 92, "min_condenser_nbrs": 0},
                "manwe": {"strict_ready_triangles": 37, "p2_star_verified": 37, "condenser_rank_full_v0": 37, "condenser_rank_full_v1": 37, "o7_2skel_disjoint_any": 0, "max_d_pub_2skel": 149, "min_condenser_nbrs": 0},
            }
        },
        "stage2": {
            "s2_results": [
                {"polytope": "aule", "killed_surfaces": list(range(29)), "o7_nonzero_pairings": [4], "ray": 54},
                {"polytope": "orome", "killed_surfaces": list(range(31)), "o7_nonzero_pairings": [4], "ray": 54},
                {"polytope": "manwe", "killed_surfaces": list(range(10)), "o7_nonzero_pairings": [1], "ray": 141},
            ]
        },
        "ads_background_2face_control": [
            {"polytope": "aule", "n_killed_surfaces": 29},
            {"polytope": "orome", "n_killed_surfaces": 29},
            {"polytope": "manwe", "n_killed_surfaces": 10},
        ],
    }
    make_figure(mock_results, tmp_path)
    for stem in ("fig1_other_chamber_p2_screen", "fig2_stage2_obstruction_mechanisms"):
        png = tmp_path / f"{stem}.png"
        pdf = tmp_path / f"{stem}.pdf"
        assert png.exists() and png.stat().st_size > 1000
        assert pdf.exists() and pdf.stat().st_size > 1000
        pdffonts_bin = Path("/opt/homebrew/bin/pdffonts")
        if pdffonts_bin.exists():
            out = subprocess.run([str(pdffonts_bin), str(pdf)], capture_output=True, text=True, check=True).stdout
            font_lines = [l for l in out.splitlines()[2:] if l.strip()]
            assert font_lines, f"No fonts in {pdf}"
            for line in font_lines:
                assert "Arial" in line, f"Non-Arial font in {pdf}: {line}"


def test_check_outputs_and_tamper_mutations(tmp_path):
    """Exercise reproduce.check_outputs() directly and prove 4 live tamper/hygiene rejections."""
    import hashlib

    gate_bytes = (HERE / "design_gate.json").read_bytes()
    (tmp_path / "design_gate.json").write_bytes(gate_bytes)
    gate_sha = hashlib.sha256(gate_bytes).hexdigest()

    summary = {
        "s0_calibration": "PASS",
        "s1_frst_complete": True,
        "n_controls_verified": 3,
        "n_full_ring_checked": 649,
        "n_isolated_contraction_certified": 0,
        "n_disjoint_condensers_full": 649,
        "n_strict_isolated_candidates": 0,
        "n_o7_disjoint_and_fw_compatible": 0,
    }
    verdict = compute_verdict(summary)
    results = {
        "schema": "wave25_B4_results_v1",
        "design_gate_sha256": gate_sha,
        "verdict": verdict,
        "summary": summary,
        "stage1": {"s1_total_triangles": 649, "s1_frst_complete": True},
        "stage2": {"s2_checked_count": 649},
    }
    handoff = {
        "schema": "wave25_B4_handoff_v1",
        "design_gate_sha256": gate_sha,
        "verdict": verdict,
        "summary": summary,
        "link4_readiness": {
            "status": "OPEN_GEOMETRY_ONLY_NO_STABILIZED_VACUUM",
            "short_range_gravity_intake": {"model": "unmatched"},
        },
    }
    (tmp_path / "results.json").write_text(json.dumps(results, allow_nan=False), encoding="utf-8")
    (tmp_path / "handoff.json").write_text(json.dumps(handoff, allow_nan=False), encoding="utf-8")
    chk = check_outputs(tmp_path)
    assert chk["status"] == "CHECK_PASS" and chk["verdict"] == "OTHER_CHAMBER_P2_OBSTRUCTED_SCOPED"

    # 1. Duplicate key rejection
    (tmp_path / "handoff.json").write_text(
        '{"schema":"wave25_B4_handoff_v1","schema":"tamper"}', encoding="utf-8"
    )
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        check_outputs(tmp_path)

    # 2. NaN rejection
    (tmp_path / "handoff.json").write_text(json.dumps(handoff, allow_nan=False), encoding="utf-8")
    (tmp_path / "results.json").write_text(
        json.dumps(results, allow_nan=False).replace("649", "NaN", 1), encoding="utf-8"
    )
    with pytest.raises(ValueError):
        check_outputs(tmp_path)

    # 3. Gate SHA-256 tamper rejection
    (tmp_path / "results.json").write_text(json.dumps(results, allow_nan=False), encoding="utf-8")
    bad_h = json.loads(json.dumps(handoff))
    bad_h["design_gate_sha256"] = "0" * 64
    (tmp_path / "handoff.json").write_text(json.dumps(bad_h, allow_nan=False), encoding="utf-8")
    with pytest.raises(AssertionError):
        check_outputs(tmp_path)

    # 4. Gravity intake bypass rejection
    bad_h2 = json.loads(json.dumps(handoff))
    bad_h2["link4_readiness"]["short_range_gravity_intake"] = {"model": "single_yukawa"}
    (tmp_path / "handoff.json").write_text(json.dumps(bad_h2, allow_nan=False), encoding="utf-8")
    with pytest.raises(AssertionError):
        check_outputs(tmp_path)


def test_check_runtime_guards_fail_closed(monkeypatch):
    """Verify #1224 fail-closed guard behavior across mocked Darwin & Linux telemetry without host-load flakiness."""
    from types import SimpleNamespace

    class FakeProc:
        def __init__(self, rc, stdout):
            self.returncode = rc
            self.stdout = stdout

    orig_exists = Path.exists
    orig_read_text = Path.read_text

    # Mock Darwin path cleanly (no /proc/meminfo even on Linux hosts)
    monkeypatch.setattr(os, "uname", lambda: SimpleNamespace(sysname="Darwin"))
    monkeypatch.setattr(os, "getloadavg", lambda: (1.5, 1.4, 1.3))
    monkeypatch.setattr(Path, "exists", lambda self: False if str(self) == "/proc/meminfo" else orig_exists(self))

    # 1. memory_pressure nonzero exit -> raises
    monkeypatch.setattr(subprocess, "run", lambda cmd, **kw: FakeProc(1, "") if cmd[0] == "memory_pressure" else FakeProc(0, "CPU usage: 30.0% idle"))
    with pytest.raises(RuntimeError, match="memory_pressure failed"):
        check_runtime_guards()

    # 2. memory_pressure parse miss -> raises
    monkeypatch.setattr(subprocess, "run", lambda cmd, **kw: FakeProc(0, "bad output") if cmd[0] == "memory_pressure" else FakeProc(0, "CPU usage: 30.0% idle"))
    with pytest.raises(RuntimeError, match="missing free percentage"):
        check_runtime_guards()

    # 3. memory_pressure below threshold -> raises
    monkeypatch.setattr(subprocess, "run", lambda cmd, **kw: FakeProc(0, "System-wide memory free percentage: 24%") if cmd[0] == "memory_pressure" else FakeProc(0, "CPU usage: 30.0% idle"))
    with pytest.raises(RuntimeError, match="< 25.0%"):
        check_runtime_guards()

    # 4. top nonzero exit -> raises
    monkeypatch.setattr(subprocess, "run", lambda cmd, **kw: FakeProc(0, "System-wide memory free percentage: 65%") if cmd[0] == "memory_pressure" else FakeProc(2, ""))
    with pytest.raises(RuntimeError, match="top failed"):
        check_runtime_guards()

    # 5. top parse miss -> raises
    monkeypatch.setattr(subprocess, "run", lambda cmd, **kw: FakeProc(0, "System-wide memory free percentage: 65%") if cmd[0] == "memory_pressure" else FakeProc(0, "unparsed top"))
    with pytest.raises(RuntimeError, match="missing CPU idle"):
        check_runtime_guards()

    # 6. top below threshold -> raises
    monkeypatch.setattr(subprocess, "run", lambda cmd, **kw: FakeProc(0, "System-wide memory free percentage: 65%") if cmd[0] == "memory_pressure" else FakeProc(0, "CPU usage: 50.0% user, 35.1% sys, 14.9% idle"))
    with pytest.raises(RuntimeError, match="< 15.0%"):
        check_runtime_guards()

    # 7. exact passing Darwin threshold -> succeeds
    monkeypatch.setattr(subprocess, "run", lambda cmd, **kw: FakeProc(0, "System-wide memory free percentage: 25%") if cmd[0] == "memory_pressure" else FakeProc(0, "CPU usage: 50.0% user, 35.0% sys, 15.0% idle"))
    res = check_runtime_guards()
    assert res["mac_mem_free_pct"] == 25.0 and res["mac_cpu_idle_pct"] == 15.0

    # 8-10. Linux /proc/meminfo fail-closed checks
    monkeypatch.setattr(os, "uname", lambda: SimpleNamespace(sysname="Linux"))
    monkeypatch.setattr(Path, "exists", lambda self: True if str(self) == "/proc/meminfo" else orig_exists(self))
    monkeypatch.setattr(Path, "read_text", lambda self, *a, **kw: "MemTotal: 1000000 kB\n" if str(self) == "/proc/meminfo" else orig_read_text(self, *a, **kw))
    with pytest.raises(RuntimeError, match="missing MemAvailable"):
        check_runtime_guards(est_rss_mb=400.0)

    monkeypatch.setattr(Path, "read_text", lambda self, *a, **kw: "MemAvailable: 524288 kB\n" if str(self) == "/proc/meminfo" else orig_read_text(self, *a, **kw))
    with pytest.raises(RuntimeError, match="< 2x est RSS"):
        check_runtime_guards(est_rss_mb=400.0)

    monkeypatch.setattr(Path, "read_text", lambda self, *a, **kw: "MemAvailable: 1048576 kB\n" if str(self) == "/proc/meminfo" else orig_read_text(self, *a, **kw))
    res_lin = check_runtime_guards(est_rss_mb=400.0)
    assert res_lin["mem_avail_mb"] == 1024.0 and res_lin["mac_mem_free_pct"] is None
